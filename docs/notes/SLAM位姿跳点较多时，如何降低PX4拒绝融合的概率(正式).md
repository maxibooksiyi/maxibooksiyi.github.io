PX4在基于SLAM位姿进行定位时，如果SLAM位姿有较大位姿跳变点，PX4有可能出现拒绝融合的情况，如果连续多次都拒绝融合，老一点版本如1.12.3的PX4持续5秒拒绝融合就切为定高了，拒绝融合期间无人机在水平位置上实际是飘的，持续7秒拒绝融合EKF就reset了，但此时无人机已经飘了7秒钟了一般已经飘得较远了，新一些的版本如1.17.0,1.16.0的PX4是持续一秒拒绝融合EKF就reset了，这种相对不会有较大影响。   
> 其实只要发生拒绝融合后无人机就实际上是在定高飞行了，因为水平位置估计纯靠IMU积分来得到了，高度还可以靠气压计，飞控飞行模式会过5秒才显示地切为定高（持续5秒拒绝融合的情况下）。  

> reset操作的本质是主动将EKF的位置参考原点和偏航四元数强制对齐到跳变后的SLAM位姿,同时显式放大对应状态的协方差(降低确定性)、重置bias估计器并刷新融合时间戳，使滤波器从一个"新的、可信但带有较大不确定性"的初始状态继续融合。这样就把原本可能因新息过大而被gate拒绝的阶跃跳变，转换成一次受控的状态重初始化，从而避免长时间拒绝融合、纯IMU漂移或强行融合导致的不稳定，reset时位置环和姿态环也会做出一些调整来保证无人机的稳定，这也是一个很好应对比如SLAM回环这种位姿跳变的方法。reset操作我在 https://mp.weixin.qq.com/s/kjdyB-8esETN6J97Wo_rRg 里reset_counter一节有讲解。      

对于SLAM位姿跳点较多的情况，这个在室内一般不会出现，室内的SLAM位姿一般可能也就厘米级的跳动，出现几十厘米甚至米级的位姿跳点，一般是在较高的空中环境跑视觉SLAM时可能出现，而且和SLAM特性有关，比如基于优化的SLAM可能相对容易出现跳点，如果是滤波的SLAM则不容易出现跳点，但基于滤波的SLAM也不太适合高空环境，在高空时，图像像素的地面采样间距（Ground Sampling Distance，简称GSD，表示每个像素所代表的在地面上区域大小）会比较大，所以基于此估计出来的位姿的不确定性就比较大，也就是方差较大，就有可能出现一些较大跳点，造成PX4飞控的拒绝融合，如下图所示。   

![输入图片说明](picture/202606071704.png)
图片中的红线是EKF估计出的local position的x，绿线是视觉位姿（已转到飞控坐标系下）中的x。  
图片中蓝线是estimator_status_flags_0.reject_hor_pos，可以反应是否发生水平位置观测值的拒绝融合，它是bool类型，值为0或者1，为1时表示水平位置观测值被拒绝。  
蓝线发生跳变的地方就说明发生了拒绝融合   

但如果大部分时候只是个别的位姿有异常跳变，而SLAM位姿整体是稳定准确的，没有发散(我所使用的SLAM的特性如此)，而且跳变点基本是短暂跳出去再跳回来这种（如上图所示），这样导致PX4频繁拒绝融合甚至切定高感觉没有必要，我们该如何使得PX4在面对这种跳点较多但整体稳定的SLAM位姿时，降低PX4拒绝融合的概率，避免出现拒绝融合甚至连续的拒绝融合导致比如切定高的情况。( **结论在文末，想看结论的可以直接到文末，前面会先进行一些原理分析** )   
说明:这里指类似于冲激信号类的跳点，跳出去后短时间内又会跳回来这种，类似于噪声，不是指阶跃信号类的跳点，比如回环检测导致的SLAM位姿的跳变，这是系统层面的跳变了，这个是跳出去不会跳回来了的，这种很容易导致连续的多次拒绝融合最后导致切定高，这种跳变如果较大更建议借助于reset_counter来应对，也更安全稳定。  

对于这种冲激信号类噪声类的跳变点，当然一种简单的处理方法可以对这种含有跳点的SLAM位姿再做一层滤波，滤掉这些离散跳变点，然后再发送给飞控，但是飞控本身就是EKF滤波融合，其实也可以就直接让飞控来做。   

那我们需要首先弄清楚PX4为什么会拒绝融合，发生拒绝融合，其实是因为PX4对SLAM位姿在融合前做了置信度检查。  

置信度检查我先用大白话说下就是看这次输入的观测值是和预测值偏离得大不大，如果偏离得比较大，就视为异常值，拒绝融合。   

这个偏离的偏差值到底多大算作异常需要有个方法衡量，这里用的方法叫卡方检验。  

PX4的卡方检验我也先一句话点明本质说清楚：  

**假设新息$y$（观测 - 预测）服从高斯分布 $\mathcal{N}(0, \sigma^2)$，即标准差为$\sigma$，新息的绝对值在n个标准差$\sigma$大小以内视为正常，超出n个标准差$\sigma$大小则视为异常，拒绝融合，这个n的大小可以通过飞控参数设定，默认为5。** 

然后我们将对其进行详细说明  

## 卡方检验

PX4的置信度检查其实就是单变量卡方检验，其检验统计量服从自由度为 1 的卡方分布（$\chi^2(1)$）；由于该检验统计量的平方根服从标准正态分布，因此在统计上等价于一维高斯检验。（单变量卡方检验与双侧高斯检验在数学上完全等价）      

自由度为1的卡方分布的概念如下  
设随机变量 $Z \sim \mathcal{N}(0, 1)$（即标准正态分布），令  
$$
X = Z^2
$$  
则 $ X $ 的概率分布称为**自由度为 1 的卡方分布**，记作：  
$$
X \sim \chi^2(1)
$$

下图是不同自由度的卡方分布的概率密度函数图，注意一自由度的卡方分布概率密度函数是一个单调递减的函数(大于0的区间)。
![输入图片说明](picture/202606250721.png)

### 卡方检验的基本原理

卡方检验是一类**基于卡方分布 $\chi^2(k)$ 的假设检验方法**，用于判断观测数据是否显著偏离某一理论模型（如零均值高斯分布）。

假设我们有一组观测残差（或新息）$y$，理论预期其服从 $\mathcal{N}(0, \sigma^2)$。  
我们想检验：**该残差是否显著偏离零均值高斯模型？**

**步骤如下**：
1. **原假设** $H_0$：$y \sim \mathcal{N}(0, \sigma^2)$  
   （即系统模型与噪声假设成立，无异常）
2. **标准化**：定义  
   $$
   z = \frac{y - 0}{\sigma} = \frac{y}{\sigma} \sim \mathcal{N}(0, 1) \quad \text{（在 } H_0 \text{ 下）}
   $$
3. **构造检验统计量**：  
   $$
   T = z^2 = \left(\frac{y}{\sigma}\right)^2 \sim \chi^2(1)
   $$
4. **拒绝域**：


**卡方视角**
  - 检验统计量：$T = z^2 = \left(\frac{y}{\sigma}\right)^2$
  - 拒绝域：$T > \chi^2_{1,\,1-\alpha}$
  - 含义：$z^2$ 太大 → 偏离零均值太远（无论正负）

**高斯视角**
  - 检验统计量：$|z| = \left|\frac{y}{\sigma}\right|$
  - 拒绝域：$|z| > z_{1-\alpha/2}$
  - 含义：标准化残差绝对值太大 → 落在双侧尾部

其中：
- $\alpha$是拒绝域的面积（总面积为1），也可以简单理解为拒绝的概率。  
- $\chi^2_{1,\,1-\alpha}$ 是自由度为 1 (左边的1代表1自由度)的卡方分布在左侧累计概率为 $1-\alpha$ 处的分位点的值——也就是横轴上满足右侧尾部面积为 $\alpha$的那个实数坐标值（总面积为 1）；
- $z_{1-\alpha/2}$ 是标准正态分布在左侧累计概率为 $1-\alpha/2$ 的分位点的值——也就是横轴上满足右侧尾部面积为 $\alpha/2$ 的正实数坐标，其对称点 $-z_{1-\alpha/2}$ 对应左侧尾部面积也为 $\alpha/2$，双侧尾部总面积为 $\alpha$（总面积为 1）；
- 且有恒等式：  
  $$
  \sqrt{\chi^2_{1,\,1-\alpha}} = z_{1-\alpha/2}
  $$  
  所以两套拒绝域完全等价。  
> 正态分布分位点 $z_p$ 里的 $p$ 通常表示左侧累计概率，本身不是双侧概率；如果用于双侧检验，需要把双侧显著性水平 $\alpha$ 分到两侧，因此使用 $z_{1-\alpha/2}$。

![输入图片说明](picture/202606242208.png)



**PX4 实现中的拒绝域（工程化简写）**  
PX4 不直接用 $\chi^2$ 或 $z$ 表达式，而是用一个预设的标准化门限 `gate`（即$\sqrt{\chi^2_{1,\,1-\alpha}}$的数值也是 $z_{1-\alpha/2}$ 的数值，$\alpha$ 与 `gate` 的对应关系既可以通过标准正态分布表查 $z_{1-\alpha/2}$，也可以通过卡方分布表查 $\chi^2_{1,1-\alpha}$ 后再开平方，例如 `gate = 3` 对应 $\alpha \approx 0.0027$），在高斯分布下`gate`可以理解为$y$偏离了均值多少倍的标准差，这个倍数就是`gate`：
- 检验条件是：  
  $$
  |z| = \left|\frac{y}{\sigma}\right| \le \text{gate}
  $$
- 拒绝域 = 该条件不成立的部分，即：
  $$
  |z| > \text{gate} \quad \text{或等价地} \quad |y| > \text{gate} \cdot \sigma
  $$



本质就是判断 $\mathbf{y}$ 是否落在以 0 为中心、标准差为 $\sqrt{S}$ 的高斯置信区间内（即是否在 $k\sigma$ 范围内，$k$ 为门限 `gate`）  
> 注意：在卡方空间拒绝域是单侧的（右尾），但等价于双侧在高斯空间——这正是“单变量卡方检验 = 双侧高斯检验”的核心原因。

总结一下就是：  
在假设检验框架下，我们设定原假设 $H_0$：观测数据 $y$ 服从理论分布（如 $\mathcal{N}(0, \sigma^2)$）。    
若标准化残差 $z = y/\sigma$ 的平方 $z^2$ 落入卡方分布 $\chi^2(1)$ 的右尾拒绝域（即 $z^2 > \chi^2_{1,\,1-\alpha}$），    
则说明：该观测结果在 $H_0$ 成立时发生的概率小于我们设定的阈值 $\alpha$。   
我们因此认为此数据不太可能来自 $H_0$ 所假设的分布 —— 即认为该数据显著偏离理论模型(假设$H_0$里的分布)，对于假设$H_0$而言是一个异常值，所以拒绝使用。  


卡方检验在SLAM里也有很多应用，比如在ORBSLAM里，会假设重投影误差服从高斯分布，通过卡方检验来剔除外点( https://zhuanlan.zhihu.com/p/58556978 )。  




来依次说下这些概念  
观测新息（Innovation）
- 定义：**实际观测量** 与 **基于当前状态预测的观测量** 之间的差值  
  $$ y = z - h(\hat{x}) $$
  其中：
  - $z$：传感器实际观测值（如SLAM给出的位置）；
  - $h(\hat{x})$：由当前状态估计 $\hat{x}$ 经过观测模型 $h(\cdot)$ 预测出的观测值；
  - $y$：即新息，单位与观测量一致。

我们的检验目标就是：**判断 $y$ 是否落在以 0 为中心、标准差为 $\sqrt{S}$ 的高斯置信区间内（即是否在 $k\sigma$ 范围内，$k$ 为门限 `gate`）**。  

既然要对新息做卡方检验，那么需要新息是服从高斯分布的，这有赖于一些前提假设，基于这些前提假设我们可以得出新息是服从高斯分布并且推导其协方差，进而对新息做卡方检验。  

### 核心前提：高斯假设与线性化  

在EKF（扩展卡尔曼滤波）框架下，PX4对状态和观测建模时，默认采用以下关键假设：

1. 状态后验分布为高斯分布：  
   $\hat{x} \sim \mathcal{N}(\hat{x}, P)$  
   （状态估计值 $\hat{x}$ 是均值，协方差 $P$ 描述不确定性）

2. 观测模型在当前工作点线性化：  
   $h(x) \approx h(\hat{x}) + H(x - \hat{x})$，其中 $H = \frac{\partial h}{\partial x}\big|_{\hat{x}}$

3. 观测噪声为零均值高斯白噪声：  
   $v \sim \mathcal{N}(0, R)$

→ 在这些假设下，新息  
$$
y = z - h(\hat{x})
$$  
的理论分布为：
$$
y \sim \mathcal{N}\big(0,\ S\big), \quad \text{其中 } S = H P H^\top + R
$$

这是进行卡方检验的理论基础。  

下面详细说下新息方差$S = H P H^\top + R$的推导过程  

### 新息协方差的严格推导
新息协方差，对于单变量观测，$S$退化为一个标量，此时也可称为新息方差。  
新息本身由观测-预测得到，所以新息的方差由观测的方差和预测的方差组成，预测的方差又是由状态量的方差经过观测方程得到的，更具体地说是一阶线性化后的观测矩阵$H$。  
观测的方差和预测的方差相加便得到了新息的方差，为了在数学上严格地证明这个直观结论，推导过程如下：


#### 1. 系统定义与线性化

为了将前面的 EKF 假设转化为严密的数学推导，我们先明确系统各变量的数学表达：

- **状态与误差**：
  设真实状态为 $x \in \mathbb{R}^n$，滤波器的状态估计为 $\hat{x} \in \mathbb{R}^n$。  
  定义状态估计误差为 $\tilde{x} \triangleq x - \hat{x}$。在系统设定下它服从高斯分布，其协方差即为状态估计协方差矩阵 $P$：
  $$
  \tilde{x} \sim \mathcal{N}(0, P), \quad \text{其中 } P = \mathbb{E}[\tilde{x} \tilde{x}^\top]
  $$
- **观测模型与噪声**：
  传感器的实际观测值 $z$ 由真实状态经过映射函数 $h(x)$，并叠加观测噪声 $v$ 而来：
  $$
  z = h(x) + v, \quad v \sim \mathcal{N}(0, R), \quad v \perp \tilde{x}
  $$
  这里 $h(x)$ 是非线性观测模型函数。$v$ 是观测系统引入的高斯白噪声（包含传感器底噪、量化误差等），其协方差矩阵为 $R = \mathbb{E}[v v^\top]$。由于 $R$ 是由传感器硬件等外部因素决定的先验知识，因此它与滤波器的内部状态误差相互独立，即 $v \perp \tilde{x}$。
- **一阶局部线性化**：
  （KF 要求 状态转移函数f(x,u) 和 观测模型函数h(x) 全部线性；EKF 允许 状态转移函数f(x,u) 和 观测模型函数h(x) 非线性，但需在当前工作点用一阶泰勒展开（即计算雅可比矩阵）转化为“局部线性”问题，再套用 KF 公式。）我们在当前状态估计点 $\hat{x}$ 处做一阶泰勒展开，将模型近似为局部线性关系：
  $$
  h(x) \approx h(\hat{x}) + H (x - \hat{x}) = h(\hat{x}) + H \tilde{x}
  $$
  其中 $H = \left. \frac{\partial h}{\partial x} \right|_{x = \hat{x}} \in \mathbb{R}^{m \times n}$ 就是我们常说的观测矩阵（雅可比矩阵）。


#### 2. 新息的展开计算

$$
y \triangleq z - h(\hat{x})
$$

代入模型：
$$
\begin{aligned}
y &= \big(h(x) + v\big) - h(\hat{x}) \\
  &= \big(h(x) - h(\hat{x})\big) + v \\
  &\approx H \tilde{x} + v
\end{aligned}
$$

#### 3. 协方差计算

$$
\begin{aligned}
S &\triangleq \mathrm{Cov}(y) = \mathbb{E}[y y^\top] \\
  &= \mathbb{E}\big[(H \tilde{x} + v)(H \tilde{x} + v)^\top\big] \\
  &= \mathbb{E}\big[ H \tilde{x} \tilde{x}^\top H^\top + H \tilde{x} v^\top + v \tilde{x}^\top H^\top + v v^\top \big] \\
  &= H \, \mathbb{E}[\tilde{x} \tilde{x}^\top] \, H^\top 
     + H \, \mathbb{E}[\tilde{x} v^\top] 
     + \mathbb{E}[v \tilde{x}^\top] \, H^\top 
     + \mathbb{E}[v v^\top]
\end{aligned}
$$

利用独立性假设 $ \tilde{x} \perp v $，得：
- $ \mathbb{E}[\tilde{x} v^\top] = \mathbb{E}[\tilde{x}] \, \mathbb{E}[v^\top] = 0 $
- $ \mathbb{E}[v \tilde{x}^\top] = 0 $

因此：
$$
\boxed{
S = H P H^\top + R
}
$$

其中：
- $ H P H^\top $：**状态估计不确定性经观测模型传播到观测空间的部分**
- $ R $：**观测噪声的固有不确定性**
- $ S \in \mathbb{R}^{m \times m} $：新息 $ y \in \mathbb{R}^m $ 的协方差矩阵


 **$S = H P H^\top + R$ 是新息的理论协方差**，是严格由高斯线性系统假设推导出的。 


### 标准化  
得到$y \sim \mathcal{N}\big(0,\ S\big), \quad \text{其中 } S = H P H^\top + R $ 后，我们可以对其进行标准化，除以标准差归一化为标准正态分布。  

然后通过标准化我们可以得到卡方分布  


对任意正态随机变量 $y \sim \mathcal{N}(\mu, \sigma^2)$，定义其标准化变量：
$$
z = \frac{y - \mu}{\sigma}
$$
则有：
$$
z \sim \mathcal{N}(0, 1)
$$

应用到本例：
- $ \mu = 0 $
- $ \sigma = \sqrt{S} $

因此：
$$
\boxed{z \triangleq \frac{y}{\sqrt{S}} \sim \mathcal{N}(0, 1)}
$$

> 线性变换下的正态分布不变性——若 $ y $ 是高斯分布，其线性缩放仍是高斯分布；除以标准差即归一化为标准正态分布。


平方后得到卡方分布

设 $z \sim \mathcal{N}(0, 1)$，定义：
$$
\chi^2 = z^2
$$

根据卡方分布的定义：若 $Z_1, \dots, Z_k \overset{\text{i.i.d.}}{\sim} \mathcal{N}(0,1)$，则 $\sum_{i=1}^k Z_i^2 \sim \chi^2(k)$  

当 $ k = 1 $ 时：
$$
\boxed{z^2 \sim \chi^2(1)}
$$

因此：
$$
\left( \frac{y}{\sqrt{S}} \right)^2 = \frac{y^2}{S} \sim \chi^2(1)
$$ 


这样知道了新息的协方差之后我们就可以做卡方检验了，令



  $$
  \gamma = \frac{|y|}{\sqrt{S}}
  $$
  若 $\gamma > \text{gate}$，比如$\text{gate}$为5，代表新息偏离均值超过了5倍的标准差了，即超出 5σ 范围，显著偏离我们所假设的零均值高斯分布，是异常值，所以需要**拒绝融合**（防止污染状态估计），这也就是PX4里的统计置信度检查，统计置信度检查的本质是用卡方检验来判断新息是否在预期置信区间内。  


现在清楚了卡方检验的原理之后我们再结合PX4具体代码看看
  

## 结合PX4代码分析  
说明：本节所列PX4代码为PX4 main分支最新代码（202606）  

我们先简单看一下SLAM位姿由板载计算机进入PX4基本流程

基于mavros的流程
```
SLAM位姿话题 → /mavros/vision_pose/pose → mavros → VISION_POSITION_ESTIMATE (102) mavlink消息 → PX4/src/modules/mavlink/mavlink_receiver.cpp → vehicle_visual_odometry（uORB）→ EKF2
```
基于micro XRCE-DDS的流程
```
SLAM位姿话题 → /fmu/in/vehicle_visual_odometry → Micro XRCE-DDS Agent → uxrce_dds_client(PX4)  → vehicle_visual_odometry（uORB）→ EKF2
```

它们都是把SLAM位姿最终转为vehicle_visual_odometry uORB消息后来被EKF2模块订阅  

PX4的EKF2模块订阅到vehicle_visual_odometry uORB消息后的取值操作是在EKF2::UpdateExtVisionSample函数（PX4-Autopilot\src\modules\ekf2\EKF2.cpp）里。

SLAM位姿在EKF2内部处理的函数调用链条如下，可以看到最终在融合前都会进行置信度检查    
![输入图片说明](picture/202606250943.png)

这里以SLAM水平位置的融合为例，水平位置融合前对水平位置新息做置信度检查的操作是在  
PX4-Autopilot\src\modules\ekf2\EKF\aid_sources\external_vision\ev_pos_control.cpp的controlEvPosFusion函数里  
包含计算新息，计算新息方差，置信度检查的操作，相关代码如下  
```
	const Vector2f measurement_var{
		math::max(pos_cov(0, 0), sq(_params.ekf2_evp_noise), sq(0.01f)),
		math::max(pos_cov(1, 1), sq(_params.ekf2_evp_noise), sq(0.01f))
	};

	const Vector2f position = measurement - _ev_pos_b_est.getBias();
	const Vector2f pos_obs_var = measurement_var + _ev_pos_b_est.getBiasVar();  

	updateAidSourceStatus(aid_src,
			      ev_sample.time_us,                                      // sample timestamp
			      position,                                               // observation
			      pos_obs_var,                                            // observation variance
			      position_estimate - position,                           // innovation
			      Vector2f(getStateVariance<State::pos>()) + pos_obs_var, // innovation variance
			      math::max(_params.ekf2_evp_gate, 1.f));             // innovation gate
```

其中
```position_estimate - position```是计算新息  

新息协方差 $S = H P H^\top + R$ 就对应着```Vector2f(getStateVariance<State::pos>()) + pos_obs_var```，也就是$H P H^\top$对应着而```Vector2f(getStateVariance<State::pos>())```，$R$对应着```pos_obs_var```，而```pos_obs_var = measurement_var + _ev_pos_b_est.getBiasVar()```，

measurement_var又由下面组成  
```
	const Vector2f measurement_var{
		math::max(pos_cov(0, 0), sq(_params.ekf2_evp_noise), sq(0.01f)),
		math::max(pos_cov(1, 1), sq(_params.ekf2_evp_noise), sq(0.01f))
	};
```
- pos_cov(i, i)：来自外部如SLAM系统的方差（如通过/fmu/in/vehicle_visual_odometry（micro XRCE-DDS方式）或/mavros/odometry/out（mavros方式）传入的SLAM位置测量噪声/观测误差方差）；  
- _params.ekf2_evp_noise：通过飞控参数EKF2_EVP_NOISE配置的观测(SLAM位置)噪声标准差(注意不是方差)，默认值是0.1m；  
- 0.01f：硬性下限（1cm），防止数值不稳定。   


对于_ev_pos_b_est.getBiasVar()， bias 主要是给GPS 和 EV 同时存在时用的，bias是估计EV 水平位置参考系 和 GNSS 当前水平位置参考系之间的偏移，没有 GPS/GNSS 位置参与，EV position bias fusion 不会激活，因此它不会真正估计 EV-GNSS 水平位置偏移。纯视觉从启动开始使用时，这个 bias 是 0 。

当处于纯视觉无 GPS 定位模式（即 _control_status.flags.gnss_pos == false）时：
```
_ev_pos_b_est.getBiasVar()
```
的值为：
```
Vector2f(0.0f, 0.0f)
```
具体逻辑在PX4-Autopilot\src\modules\ekf2\EKF\aid_sources\external_vision\ev_pos_control.cpp的startEvPosFusion()函数里：  

startEvPosFusion() 内部逻辑如下    
    若有 GNSS（_control_status.flags.gnss_pos == true）：  
    → 设置偏置（setBias）、激活偏置融合（setFusionActive）    
    若无 GNSS（纯视觉）：  
    → 重置水平位置到 EV 测量值（resetHorizontalPositionTo）  
    → 调用 _ev_pos_b_est.reset() （将偏置方差清零 → _state_var = 0.0f）  
    → 设置 _control_status.flags.ev_pos = true  

startEvPosFusion()函数具体代码如下  
PX4-Autopilot\src\modules\ekf2\EKF\aid_sources\external_vision\ev_pos_control.cpp
```
void Ekf::startEvPosFusion(const Vector2f &measurement, const Vector2f &measurement_var,
			   estimator_aid_source2d_s &aid_src)
{
	// activate fusion
	// TODO:  (_params.position_sensor_ref == PositionSensor::EV)
	if (_control_status.flags.gnss_pos) {
		ECL_INFO("starting %s fusion", EV_AID_SRC_NAME);
		_ev_pos_b_est.setBias(-getLocalHorizontalPosition() + measurement);
		_ev_pos_b_est.setFusionActive();

	} else {
		ECL_INFO("starting %s fusion, resetting state", EV_AID_SRC_NAME);
		//_position_sensor_ref = PositionSensor::EV;
		_information_events.flags.reset_pos_to_vision = true;
		resetHorizontalPositionTo(measurement, measurement_var);
		_ev_pos_b_est.reset();
	}

	aid_src.time_last_fuse = _time_delayed_us;

	_nb_ev_pos_reset_available = 5;
	_information_events.flags.starting_vision_pos_fusion = true;
	_control_status.flags.ev_pos = true;
}
```
_ev_pos_b_est.reset()函数内容如下，可以看到_state_var被赋值为0了。  
PX4-Autopilot\src\modules\ekf2\EKF\bias_estimator\position_bias_estimator.hpp
```
#include "bias_estimator.hpp"

	void reset()
	{
		_bias[0].reset();
		_bias[1].reset();
	}
```

PX4-Autopilot\src\modules\ekf2\EKF\bias_estimator\bias_estimator.hpp
```
	void reset()
	{
		_state = 0.f;
		_state_var = 0.f;
		_signed_innov_test_ratio_lpf.reset(0.f);
		_time_since_last_negative_innov = 0.f;
		_time_since_last_positive_innov = 0.f;
	}
```

PX4-Autopilot\src\modules\ekf2\EKF\bias_estimator\position_bias_estimator.hpp
```
#include "bias_estimator.hpp"

	Vector2f getBiasVar() const { return Vector2f(_bias[0].getBiasVar(), _bias[1].getBiasVar()); }
```

PX4-Autopilot\src\modules\ekf2\EKF\bias_estimator\bias_estimator.hpp
```
float getBiasVar() const { return _state_var; }  
```


所以可以看到纯SLAM位姿定位无 GNSS 时会调用 _ev_pos_b_est.reset() ，导致两个 bias 的 _state_var 均被设为 0.0f，因此 getBiasVar() 返回 Vector2f(0.0f, 0.0f)。   

 **所以纯SLAM定位时 ```pos_obs_var = measurement_var```** ;    



有了新息，有了新息方差，就可以进行置信度检查，置信度检查是在Ekf::updateAidSourceStatus函数内部实现的  
Ekf::updateAidSourceStatus函数内部代码如下    
PX4-Autopilot\src\modules\ekf2\EKF\ekf_helper.cpp
```
void Ekf::updateAidSourceStatus(estimator_aid_source1d_s &status, const uint64_t &timestamp_sample,
				const float &observation, const float &observation_variance,
				const float &innovation, const float &innovation_variance,
				float innovation_gate) const
{
	bool innovation_rejected = false;

	const float test_ratio = sq(innovation) / (sq(innovation_gate) * innovation_variance);

	if ((status.timestamp_sample > 0) && (timestamp_sample > status.timestamp_sample)) {

		const float dt_s = math::constrain((timestamp_sample - status.timestamp_sample) * 1e-6f, 0.001f, 1.f);

		static constexpr float tau = 0.5f;
		const float alpha = math::constrain(dt_s / (dt_s + tau), 0.f, 1.f);

		// test_ratio_filtered
		if (PX4_ISFINITE(status.test_ratio_filtered)) {
			status.test_ratio_filtered += alpha * (matrix::sign(innovation) * test_ratio - status.test_ratio_filtered);

		} else {
			// otherwise, init the filtered test ratio
			status.test_ratio_filtered = test_ratio;
		}

		// innovation_filtered
		if (PX4_ISFINITE(status.innovation_filtered)) {
			status.innovation_filtered += alpha * (innovation - status.innovation_filtered);

		} else {
			// otherwise, init the filtered innovation
			status.innovation_filtered = innovation;
		}


		// limit extremes in filtered values
		static constexpr float kNormalizedInnovationLimit = 2.f;
		static constexpr float kTestRatioLimit = sq(kNormalizedInnovationLimit);

		if (test_ratio > kTestRatioLimit) {

			status.test_ratio_filtered = math::constrain(status.test_ratio_filtered, -kTestRatioLimit, kTestRatioLimit);

			const float innov_limit = kNormalizedInnovationLimit * innovation_gate * sqrtf(innovation_variance);
			status.innovation_filtered = math::constrain(status.innovation_filtered, -innov_limit, innov_limit);
		}

	} else {
		// invalid timestamp_sample, reset
		status.test_ratio_filtered = test_ratio;
		status.innovation_filtered = innovation;
	}

	status.test_ratio = test_ratio;

	status.observation = observation;
	status.observation_variance = observation_variance;

	status.innovation = innovation;
	status.innovation_variance = innovation_variance;

	if ((test_ratio > 1.f)
	    || !PX4_ISFINITE(test_ratio)
	    || !PX4_ISFINITE(status.innovation)
	    || !PX4_ISFINITE(status.innovation_variance)
	   ) {
		innovation_rejected = true;
	}

	status.timestamp_sample = timestamp_sample;

	// if any of the innovations are rejected, then the overall innovation is rejected
	status.innovation_rejected = innovation_rejected;

	// reset
	status.fused = false;
}
```

它先计算了一个test_ratio，然后看test_ratio是否大于1  
```
	const float test_ratio = sq(innovation) / (sq(innovation_gate) * innovation_variance);
```
对应的公式是 $\text{test_ratio} = \left( \frac{y}{\text{gate} \cdot \sqrt{S}} \right)^2 = \frac{y^2}{\text{gate}^2 \cdot S}$  

- `gate` = `innovation_gate`（如 `EKF2_EVP_GATE = 5.0`），是**标准差倍数门限（sigma gate）**

统计置信度检查是在  
```
	if ((test_ratio > 1.f)
	    || !PX4_ISFINITE(test_ratio)
	    || !PX4_ISFINITE(status.innovation)
	    || !PX4_ISFINITE(status.innovation_variance)
	   ) {
		innovation_rejected = true;
	}
```
PX4_ISFINITE(x)是 PX4 中定义的一个宏，等价于标准 C++ 的 `std::isfinite(x)`，用于判断一个浮点数是否为有限值（即：既不是 `NaN`（Not a Number），也不是 `+∞` 或 `-∞`）。  

```test_ratio > 1.f```对应着

$\text{test_ratio} > 1 \quad \Leftrightarrow \quad \left( \frac{y}{\sqrt{S}} \right)^2 > \text{gate}^2 \quad \Leftrightarrow \quad \left| \frac{y}{\sqrt{S}} \right| > \text{gate} \quad \Leftrightarrow \quad \gamma > \text{gate}$

和卡方检验的公式是对应的  
为什么这里阈值是 `1.0`？因为 `test_ratio` 已是 $(\gamma / \text{gate})^2$，所以 若 `gate = 5`，则 `test_ratio > 1` ⇔ $ \gamma > 5 $ 。  

超过阈值后innovation_rejected 就会被赋值为true  
```
		innovation_rejected = true;
```
innovation_rejected 为 true，会导致后续融合被跳过（跳过的是当前一轮EKF更新里的融合，下一次视觉位姿到了会重新进行置信度检查）。
在Ekf::fuseHorizontalPosition() Ekf::fuseVerticalPosition() Ekf::fuseHorizontalVelocity() Ekf::fuseVelocity() Ekf::fuseBodyFrameVelocity() Ekf::fuseYaw()这些函数里都基本一开头就对innovation_rejected进行检查，innovation_rejected为false才会执行融合，innovation_rejected = false，表示新息通过了统计置信度检查，可被滤波器安全采用，用于状态更新，innovation_rejected为true时是不执行相应融合函数的。     




## 参数调整 
现在已经知道PX4对新息的置信度检查的公式如下    
$$  
\left( \frac{y}{\sqrt{S}} \right)^2 < \text{gate}^2
$$  
去掉平方可以化为  
$$
\left|\frac{y}{\sqrt{S}}\right| < \text{gate}
$$  

我们把$S$替换为推导出的新息协方差公式$S = H P H^\top + R$ ，可以得到  

$$
\left|\frac{y}{\sqrt{HPH^T + R}}\right| < \text{gate}
$$

我们如果想让$\left|\frac{y}{\sqrt{HPH^T + R}}\right|$更不容易大于$\text{gate}$（也就是被拒绝融合的概率更低），无非是两种思路，一个是减小$\left|\frac{y}{\sqrt{HPH^T + R}}\right|$，一个是增大$\text{gate}$，我们先看一下减小$\left|\frac{y}{\sqrt{HPH^T + R}}\right|$，新息$y$我们是改变不了的，$HPH^T$我们也改变不了，唯一可以改变的是$R$，即观测噪声方差，增大$R$可以使得分母整体增大从而使得$\left|\frac{y}{\sqrt{HPH^T + R}}\right|$变小。 

基于上面的代码分析我们可以得到，$R$在代码中对应着```pos_obs_var```，纯SLAM无GPS定位时 ```pos_obs_var = measurement_var```， 

measurement_var又由下面组成  
```
	const Vector2f measurement_var{
		math::max(pos_cov(0, 0), sq(_params.ekf2_evp_noise), sq(0.01f)),
		math::max(pos_cov(1, 1), sq(_params.ekf2_evp_noise), sq(0.01f))
	};
```

所以我们想增大$R$，就可以在代码中使得```pos_cov(0, 0), sq(_params.ekf2_evp_noise), sq(0.01f)```这三者中的最大值增大    
```
		math::max(pos_cov(0, 0), sq(_params.ekf2_evp_noise), sq(0.01f)),
		math::max(pos_cov(1, 1), sq(_params.ekf2_evp_noise), sq(0.01f))
```
- pos_cov(i, i)：来自外部如SLAM系统的方差（如通过/fmu/in/vehicle_visual_odometry（micro XRCE-DDS方式）或/mavros/odometry/out（mavros方式）传入的SLAM位置测量噪声/观测误差方差）；  
- _params.ekf2_evp_noise：通过飞控参数EKF2_EVP_NOISE配置的观测(SLAM位置)噪声标准差(注意不是方差)，默认值是0.1m；  
- 0.01f：硬性下限（1cm），防止数值不稳定。     
这段代码的意思是取三者中的最大值   

下图是PX4文档中EKF2_EVP_NOISE参数的说明，默认值是0.1m    
![输入图片说明](picture/202606220912.png)

```pos_cov(0, 0), sq(_params.ekf2_evp_noise), sq(0.01f)```这三项中，在不改PX4代码的情况下，我们可以改动的是pos_cov(0, 0)和sq(_params.ekf2_evp_noise)，所以我们增大观测噪声方差$R$有两种方式，增大pos_cov(i, i)或者增大_params.ekf2_evp_noise也就是飞控参数EKF2_EVP_NOISE的值。  

增大pos_cov(i, i)，我们可以通过增大/fmu/in/vehicle_visual_odometry（micro XRCE-DDS方式）或/mavros/odometry/out（mavros方式）里面对应的xyz的误差方差，也就是在出现跳点时主动增大/fmu/in/vehicle_visual_odometry（micro XRCE-DDS方式）或/mavros/odometry/out（mavros方式）里面对应的xyz的误差方差，避免被拒绝融合，没有跳点时协方差回归到一个正常值，保证融合效果，这样在SLAM位姿比较好时跟得紧一些，SLAM跳变偏离得大时跟得弱些，是十分合理，这是我认为的最好的选择。 
> 说明：fmu/in/vehicle_visual_odometry（micro XRCE-DDS方式）或/mavros/odometry/out（mavros方式）里面对应的xyz的方差是测量误差方差，或者说观测噪声方差，不是直接的SLAM位置方差，SLAM位置方差和SLAM位置噪声/误差方差是两个东西，因为SLAM位置本身自己也在变化在动，它也有自己的均值，SLAM位置方差是SLAM位置值本身在空间中的分布方差，它的本身的方差说明不了什么，我们要的是测量误差方差，或者说观测噪声方差。

如果我们板载端发布的话题是/mavros/vision_pose/pose（mavros方式），没法传协方差，也可以通过增大飞控参数EKF2_EVP_NOISE的值来实现，EKF2_EVP_NOISE参数的默认值是0.1，单位是米，它是标准差，我们可以根据实际飞行时SLAM位姿的跳点情况，增大到比如0.5等等。增大飞控参数EKF2_EVP_NOISE的方式相比于主动增大/fmu/in/vehicle_visual_odometry或/mavros/odometry/out里面对应的协方差的缺点是，当SLAM位姿没有跳变或者说很稳定的时候，也会以这个设定的恒定的较大的方差值去融合，虽然可以降低拒绝融合的概率，但也牺牲了平常时候的融合精度，融合后的位姿可能跟SLAM位姿跟得没有那么紧了，可能导致无人机定点时晃动程度增大，不过从另一个角度看，SLAM位姿本身跳点比较多的话，就说明SLAM位姿的方差较大了，所以相应增大EKF2_EVP_NOISE也是较为合理的，只是它对所有情况下的SLAM位姿都一视同仁了。  

下面两张图是改大EKF2_EVP_NOISE参数值后的融合情况（EKF2_EVP_NOISE由0.1改大到0.5）  

EKF2_EVP_NOISE由0.1改大到0.5后，SLAM位置一米左右的跳变没有引起拒绝融合，在文章开头的图可以看到，EKF2_EVP_NOISE为默认值0.1时，一米左右甚至不到一米的跳变就会引起拒绝融合。  
![输入图片说明](picture/202606261142.png)  
不过同时可以看到EKF2_EVP_NOISE由0.1改大到0.5后融合后的位姿跟SLAM位姿跟得也没有那么紧了，下面这张图和文章开头的图对比很明显，跟踪变弱了，同样的位置波动，融合后的位置值的峰值和谷值和输入的SLAM位置的峰值和谷值会有一点距离，没有贴得那么紧。  
![输入图片说明](picture/202606261836.png)  
在实际测试中（高空环境），改大EKF2_EVP_NOISE是可以明显有效降低有位姿跳点时发生拒绝融合的概率的，同时也减少了持续的拒绝融合并切定高的发生概率（1.12.3固件的情况下），从原本频繁发生拒绝融合到几乎没有发生，保证了无人机的正常飞行。  

有没有方法既让置信度检查里的观测噪声方差$R$增大，又不改变EKF里观测的融合方差呢，也有，通过EKF2_EV_NOISE_MD参数，可以选择在融合时是使用消息里传来的协方差还是飞控参数设定的固定方差，需要把EKF2_EV_NOISE_MD设置为1，此时EKF融合时会忽略外部消息里的协方差而强制使用飞控参数EKF2_EVP_NOISE所给的标准差对应的方差，而置信度检查所用方差是取```pos_cov(i, i), sq(_params.ekf2_evp_noise), sq(0.01f)```这三者中的最大值，也就是只要pos_cov(i, i)大于sq(_params.ekf2_evp_noise)，那么就实现了，置信度检查时所用的观测噪声方差是外部消息传来的方差，而EKF融合观测时所用的方差是来自飞控参数EKF2_EVP_NOISE，这样既保证降低了拒绝融合概率，也不影响融合效果（相比于单纯增大EKF2_EVP_NOISE来降低拒绝融合概率而言）。当然这个不是最优方法，但是一个可选的操作。  
     

我们再看一下增大$\text{gate}$，增大$\text{gate}$，即增大飞控EKF2_EVP_GATE参数值，也有相应的优缺点，缺点很明显，那就是拒绝异常新息的能力变弱了（当然我们本来也就是想让它减少拒绝，所以可能也算不上缺点），好处是，比如板载端发布的话题是/mavros/vision_pose/pose，没法传协方差，只能通过增大飞控参数EKF2_EVP_NOISE的值牺牲大多数没有跳点时候的融合精度实现降低拒绝融合概率时，我们通过增大$\text{gate}$，可以不用改动参数EKF2_EVP_NOISE的值，这样可以不用牺牲大多数时候的融合精度，还可以同时降低拒绝融合概率。  

下图是PX4文档中EKF2_EVP_GATE参数的说明，默认值是5.0    
![输入图片说明](picture/202606220911.png)


当 `EKF2_EVP_GATE = 5.0` 时，门限是 5σ，对应的是 5σ（5 倍标准差）检验，即新息绝对值超过5倍标准差时，此时的观测值也就是输入PX4的SLAM位置就视为异常值，拒绝融合。    

比如新息标准差此刻是0.2米时，那么此刻的置信度检查可以接受1米以内的新息，超过1米可能就导致拒绝融合了。当然我们一般没法提前知道标准差的具体值，因为$HPH^T$是一直在实时计算更新的。但是我们也可以得出一个结论，就是新息绝对值小于EKF2_EVP_GATE * EKF2_EVP_NOISE时（当measurement_var使用sq(_params.ekf2_evp_noise)时），一定不会被拒绝，因为新息绝对值小于EKF2_EVP_GATE * EKF2_EVP_NOISE，那一定小于gate*σ，因为EKF2_EVP_NOISE < σ（当measurement_var使用sq(_params.ekf2_evp_noise)时），所以肯定不会被拒绝，比如EKF2_EVP_NOISE是0.1m，EKF2_EVP_GATE是5，那么此时小于0.5米的新息（对于跳变值可以作近似参考），一般不会拒绝融合。measurement_var使用pos_cov(i, i)的时候也是同理。所以我们在给外部消息的协方差或者EKF2_EVP_NOISE赋值时，需要设定一个多大的方差避免相应跳点被拒绝融合，可以通过这个做个简单粗略衡量，虽然新息并不严格等同于SLAM位姿的跳变量，但在做参数估计时，可以将其作为一个近似参考。            


不同 gate 值对应的卡方临界值与拒绝概率(也是高斯双侧拒绝概率)

| `gate` 门限 | 卡方统计量临界值 $c=\text{gate}^2$ | 等价高斯区间 | 拒绝概率 $P(\left( \frac{y}{\sqrt{S}} \right)^2 >\text{gate}^2)$ |  
|------------|---------|--------|------------------------------------|  
| 1.0 | 1.0 | 超出 $\pm 1\sigma$ | $0.3173$，约 $31.73\%$ |  
| 2.0 | 4.0 | 超出 $\pm 2\sigma$ | $0.0455$，约 $4.55\%$ |  
| 3.0 | 9.0 | 超出 $\pm 3\sigma$ | $0.0027$，约 $0.27\%$ |  
| **5.0** | **25.0** | **超出 $\pm 5\sigma$** | **$5.73 \times 10^{-7}$，约 $0.0000573\%$** |  

可以看到当gate = 5时，在新息服从高斯分布假设的前提下，仅有约百万分之 0.573的概率会因随机噪声而被拒绝，即约 每 174 万次观测中出现 1 次拒绝。   

但实际的新息肯定不会这么理想地符合我们的假设，所以还是需要根据实际飞行测试情况进行调整。   

### 总结
综上，可以总结出降低拒绝融合概率的操作有下面四种：    
- 有跳点时，动态增加/fmu/in/vehicle_visual_odometry（micro XRCE-DDS方式）或/mavros/odometry/out（mavros方式）消息里的误差方差。  

- 增大飞控参数EKF2_EVP_NOISE的值，不管有没有跳点，都统一使用较大方差。      

- 借助EKF2_EV_NOISE_MD参数，实现置信度检查时所用的观测噪声方差是外部消息传来的方差，而EKF融合观测时所用的方差是来自飞控参数EKF2_EVP_NOISE的平方，有跳点时，动态增加外部消息传入的协方差，既让置信度检查里的观测噪声方差$R$增大，又不改变EKF里观测的融合方差。  

- 改大门限也就是飞控参数EKF2_EVP_GATE的值。  

个人首推动态增加外部消息传入的协方差的方法，这个也最为合理，发生了跳变误差方差自然应该相应增大，其次是改大门限EKF2_EVP_GATE或者借助EKF2_EV_NOISE_MD的方式，最后是改大EKF2_EVP_NOISE参数。    

以上为个人经验，仅供参考，具体还是以实飞效果为准，而且不同SLAM的特性也不同，都需要综合考量，需要在实飞中不断调整找到适合自己的方法。  

本文所说的方法不能完全避免拒绝融合的情况，但是能显著降低其发生的概率，对于如SLAM回环引起的较大的阶跃类跳变，建议结合reset_counter进行处理,也就是通过reset_counter+1进行主动reset（reset_counter我在https://mp.weixin.qq.com/s/kjdyB-8esETN6J97Wo_rRg 里reset_counter一节有讲解），保证PX4的位姿融合和控制的稳定过渡。而且我们增大方差，就是让对观测的跟踪变弱，跳变我们一般视为异常的跳变，不强跟踪弱跟踪是对的，后面它一般会自己跳回来，但如果这是正确的跳变，比如回环引起的，这种增大方差反而就让跟踪变弱了，收敛变慢，可能就是起到一个相反的效果，所以这种阶跃类跳变建议结合reset_counter进行处理。       

经过上面操作步骤后，对于还有较低概率可能出现的拒绝融合或者持续的拒绝融合，我们可以再多加一层保障，就是把固件升级至较新固件，如1.17.0,1.16.0，避免出现较老固件如1.12.3的连续拒绝融合后过5秒切定高，过7秒才reset的情况，此时飞机可能水平方向上已经飘得比较远了，较新固件是持续拒绝融合达到1秒钟就进行reset了，相对会安全许多，就算出现持续拒绝融合，也不会超过1秒，一般不会造成较大影响。


