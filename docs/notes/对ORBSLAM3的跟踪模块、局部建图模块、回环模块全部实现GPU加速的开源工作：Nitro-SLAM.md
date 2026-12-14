ORB-SLAM3 包含三个并行运行的核心模块：**Tracking（跟踪）**、**Local Mapping（局部建图）** 和 **Loop Closing（回环）**。以前也有一些针对ORBSLAM的GPU加速工作，但基本是针对的ORBSLAM2，而且主要是对前端也就是跟踪模块做GPU加速，这个我在以前的文章《SLAM前端中的GPU加速——以vins-fusion-gpu和ORB_SLAM2_CUDA为例》里有介绍。  
![输入图片说明](picture/202608302238.png)
ORBSLAM3框架图(截自《视觉惯性SLAM:理论与源码解析》)   

2025-2026年，加拿大西蒙菲莎大学 (SFU) 的 **Reliable Systems Lab**针对 ORB-SLAM3 的这三个模块，发布了三个对应的 GPU 加速工作：**FastTrack**对跟踪模块实现GPU加速、**TurboMap**对局部建图模块实现GPU加速(turbo是加速的意思)、**FastLoop**对回环模块实现GPU加速，这三个工作都是开源的，我关注也有一段时间了，但是较为可惜的是他们没有集成在一个统一的SLAM上。我今天重新查看他们实验室的github时，惊喜地发现他们已经把FastTrack、TurboMap和FastLoop集成为了一个统一的可以对三个模块同时进行GPU加速的ORB‑SLAM3版本**Nitro-SLAM**，并且开源了，地址在https://github.com/sfu-rsl/Nitro-SLAM。

 

下面分别对这些工作做些简要介绍，如果有时间建议阅读下论文原文，会讲述得更为清晰，这几项工作的论文及代码地址如下：

- FastTrack 论文：https://arxiv.org/abs/2509.10757 ｜ 代码：https://github.com/sfu-rsl/FastTrack
- TurboMap 论文：https://arxiv.org/abs/2511.02036 ｜ 代码：https://github.com/sfu-rsl/TurboMap)
- FastLoop 论文：https://arxiv.org/abs/2603.17201 ｜ 代码：https://github.com/sfu-rsl/FastLoop
- Nitro-SLAM 代码：https://github.com/sfu-rsl/Nitro-SLAM

 



---

## 一、FastTrack：加速前端跟踪

### 1.1 问题分析

Tracking 是 SLAM 系统的入口，所有传感器数据必须先经过跟踪后才能进入其他模块。若跟踪过慢，会导致丢帧、定位漂移甚至跟踪丢失，尤其在资源受限的嵌入式设备上更为致命。

通过对 ORB-SLAM3 的分析，作者发现 Tracking 中最耗时的三个子环节是：
- **ORB 特征提取**（在 EuRoC 数据集占据主要时间）
- **立体匹配**（Stereo Matching，包括 pinhole 极线搜索和 fisheye 暴力搜索）
- **局部地图跟踪**（Track Local Map，在 TUM-VI 数据集耗时占用尤其大）

![输入图片说明](picture/202608302239.png)

### 1.2 关键设计
具体在论文第IV节  
FastTrack 设计了多个 CUDA kernel：

1. **立体匹配 GPU 化**：针对 pinhole（极线约束搜索）和 fisheye（暴力搜索）两种相机模型分别实现 GPU kernel，覆盖了 ORB-SLAM3 的完整相机模型支持。
2. **Search by Projection 并行化**：局部地图跟踪包括更新局部地图、搜索局部地图点和位姿优化三个阶段。FastTrack 重点将搜索局部地图点中的投影搜索(Search by Projection)任务offload到 GPU，即把局部地图点投影到当前帧，并在当前帧特征中寻找对应关系的过程 offload 到 GPU。(更新局部地图选择留在了CPU，原因见5，位姿优化选择了跳过，原因见4)
3. **集成已有的 ORB 特征提取 GPU 加速**（参考 Muzzini 等人的工作）。
4. **跳过局部地图跟踪(Local Map Tracking)中的位姿优化(Pose Optimization)** ：通过实验分析发现这一步可省略而且不显著影响精度。
5. **数据传输优化**：在选择哪些组件上 GPU 时需要注意避免高昂的 CPU↔GPU 数据搬运。比如FastTrack 将跟踪局部地图中更新局部地图保留在 CPU 上。这是因为，尽管此过程包含大型循环，但每次迭代的执行成本较低，而 GPU offload会导致大量数据传输。

![输入图片说明](picture/202608302240.png)


![输入图片说明](picture/202608302241.png)


### 1.3 实验结果

在 EuRoC 和 TUM-VI 数据集上、台式机与 Jetson Xavier NX 嵌入式平台上、stereo-inertial 模式下：

![输入图片说明](picture/202608302242.png)

- 整体 Tracking **最高 2.8× 加速**；
- ATE 精度与原版 ORB-SLAM3 相当；
- 与同类工作 Jetson-SLAM 相比，FastTrack 在 MH01–MH03 上 FPS 更高且轨迹误差显著更低，体现了 **速度与精度的更佳平衡**。

![输入图片说明](picture/202608302243.png)

---

## 二、TurboMap：重构局部建图后端

### 2.1 问题分析

局部建图模块负责处理关键帧，以及地图的构建、维护和优化。它包括地图点创建、地图点融合、局部束调整和冗余关键帧剔除等操作。局部建图必须在严格的延迟约束下运行，因为局部建图延迟会降低地图质量，并增加跟踪失败的风险。
TurboMap 指出，局部建图的 GPU 并行化面临两个主要挑战：

1. **共享状态同步开销**：Local Mapping 频繁读写共享地图（map points / keyframes），而其他模块同时也在访问，需用锁同步——天然制约并行性。
2. **大数据传输开销**：每次迭代要把大量关键帧与地图点数据传到 GPU，可能抵消并行收益。

也因此，先前工作大多只加速 **Local Bundle Adjustment (LBA)** 这一天然数据并行的子任务，而其他耗时组件（Map Point Creation、Map Point Fusion、Keyframe Culling）几乎无人触碰。

![输入图片说明](picture/202608302244.png)


### 2.2 关键设计
具体在论文第IV节  
TurboMap 是首个**整体性**重构 Local Mapping 的工作：

1. **重构地图点创建**：地图点创建首先在相邻关键帧之间搜索关键点对应关系，然后通过三角化确定三维位置，并检查视差、正深度、重投影误差和尺度一致性等几何及光度约束。TurboMap 重构这一流程，使关键点对应关系搜索能够在 GPU 上并行执行。
2. **并行化地图点融合**：重新设计融合阶段以避免顺序依赖。
3. **CPU 端优化关键帧剔除**：发现该步骤并行收益有限，改为 CPU 端高效实现。
4. **集成已有的 GPU LBA solver**：复用现有的 Bundle Adjustment 加速器。
5. **持久化 GPU 关键帧存储 (Persistent GPU-resident KeyFrame Storage)** ：将不变（immutable）的关键帧数据常驻 GPU，使局部建图所需的关键帧数据持续保留在 GPU 内存中，从而减少重复的数据传输和同步开销。这一设计后来也被 FastLoop 直接复用。

![输入图片说明](picture/202608302245.png)
  

![输入图片说明](picture/202608302246.png)


### 2.3 实验结果

- EuRoC 数据集 Local Mapping **平均加速 1.3×**；
- TUM-VI 数据集 **平均加速 1.6×**；
- 在台式机与嵌入式平台均保持轨迹精度。

![输入图片说明](picture/202608302247.png)


特别地，为探究系统在快速运动场景下的性能，作者设计了一个模拟需要高关键帧插入率以维持跟踪精度的实验，评估TurboMap和ORB-SLAM3在高局部建图负载下的表现，原版 ORB-SLAM3 在高负载下会跳过 LBA 和 Keyframe Culling 以节省时间，导致轨迹误差大幅恶化；而 TurboMap 凭借更高的处理能力，几乎不需跳过这些阶段，**精度显著优于原版**——如 MH01 序列中 ORB-SLAM3 轨迹明显偏离 ground truth，TurboMap 则紧贴真值。

![输入图片说明](picture/202608302248.png)

---

## 三、FastLoop：并行化回环闭合

### 3.1 问题分析
回环模块用于判断当前关键帧是否与地图中此前访问过的位置相似，并在检测到已访问区域时校正累积误差。ORB-SLAM3 的回环流程包括**回环检测**和**回环校正**。论文指出，回环检测本身可以较快完成，因此**FastLoop主要关注回环校正**，而不是回环检测。

当成功建立当前关键帧与历史关键帧之间的数据关联后，回环校正需要更新关键帧连接、利用估计的 Sim3 变换修正位姿、融合重复地图点，并在本质图上执行位姿图优化，将回环修正传播到地图中的其他关键帧。回环校正涉及全局地图范围内的操作，因此在检测到回环时可能成为显著的计算瓶颈。其挑战在于：

1. **共享数据冲突**：Loop Closing 会修改关键帧位姿、融合地图点、改变图连接，与 Tracking、Local Mapping 高度共享数据；
2. **重复计算模式**：特征关联与地图点融合反复执行，每次都涉及数据传输与 kernel 启动开销；
3. **回环 GPU 加速研究极少**：现有工作大多只优化 BA 或回环检测的神经网络部分，而对**回环校正（Loop Correction）**的核心计算几乎未有系统化 GPU 方案。

通过分析，作者发现回环校正中最耗时的是 **Loop Fusion(回环融合)** 和 **Graph Optimization(图优化)** 。

![输入图片说明](picture/202608302250.png)

### 3.2 关键设计
具体在论文第IV节  
FastLoop 主要设计包括如下：

1. **Task-level Parallelism（任务并行）**：识别那些后续才需要但当前可提前算的任务，重排执行顺序，让独立任务并发执行。
2. **Data-level Parallelism（数据并行）**：数据并行性关注的是用相同计算同时处理多个相互独立的数据元素，数据并行化有两个必需的条件，1，它们将相同操作应用到不同的数据元素上，例如单个地图点或关键帧；2，这些数据元素之间不存在依赖关系。回环闭合中适合数据级并行化的组件有投影搜索和回环融合。  
- **Projection Search**：并行化投影搜索；
- **Loop Fusion**：并行化重复的特征关联与地图点融合；
3. **GPU 内存与数据传输优化**：包括**复用 TurboMap 引入的 GPU-resident KeyFrame Storage**，每当局部建图插入新的关键帧时，FastLoop 首先将其传输到 GPU 驻留的关键帧存储中，以减少后续在 CPU 内存和 GPU 内存之间的重复数据传输。还使用了页锁定内存（pinned/page-locked memory），来加速主机到设备的数据传输等措施，具体详见论文IV.E小节。


4. **Pose Graph Optimization**：基于实验室自研的 **Graphite**（一个基于CUDA的GPU加速混合精度非线性最小二乘图优化框架）实现，采用 Levenberg–Marquardt 与自动微分，避免了如 JacobiGPU 那样仍需多次 CPU–GPU 来回的开销。


![输入图片说明](picture/202608302251.png)


![输入图片说明](picture/202608302252.png)


### 3.3 实验结果

在 Loop Closing 模块上：
- EuRoC：台式机 **1.4×**，Jetson **1.3×**；
- TUM-VI：台式机 **3.0×**，Jetson **2.4×**；
- 仅看 Loop Correction 部分，TUM-VI 台式机上甚至达到 **3.1×**；
- 轨迹精度与原版 ORB-SLAM3 相当。

### 3.4 关于Graphite

FastLoop里使用到了Graphite，Graphite 被应用于 回环中最后的 full-inertial bundle adjustment，也就是全局视觉惯性 BA。  

这个在FastLoop和Graphite的论文里都有明确说  
FastLoop论文里:  
F. Graph Optimization
The next step is an essential (pose) graph optimization to propagate the loop correction to the rest of the map,as shown in Figure 2b. To move this process to the GPU,
we rewrite the original pose graph optimization and replace the optimization library, g2o , with a GPU-accelerated
alternative, Graphite.

Graphite论文里：  
C. Case Study: Visual-Inertial Bundle Adjustment
We apply Graphite to full-inertial bundle adjustment in ORBSLAM3, which introduces several additional variables and constraints to visual bundle adjustment(Section II).

Graphite 是一个基于 CUDA C++ 和 Levenberg-Marquardt 的 GPU 加速非线性最小二乘图优化框架。它通过描述符批处理支持相同类型项目的并行处理，通过用户自定义数据类型适配复杂优化变量和约束，通过解析微分、自动微分和动态 Jacobian 提供不同的开发与内存使用选择，并通过混合精度、原地优化、图结构感知的 PCG 以及矩阵无关计算降低运行时间和 GPU 内存占用。


Graphite也是Reliable Systems Lab团队更早期工作JacobiGPU(ICRA 2024)的延伸。JacobiGPU的项目地址是：https://github.com/sfu-rsl/jacobiGPU     

## 四、Nitro-SLAM

Nitro-SLAM把上面三项工作FastTrack、TurboMap 与 FastLoop给集成到了一起，实现了一个可以同时对ORBSLAM3的跟踪模块，局部建图模块，回环模块进行GPU加速的SLAM。

Nitro-SLAM里可以通过位掩码来选择哪些模块进行GPU加速
位掩码中，每个数字位置都充当一个二进制开关：1 表示启用，0 表示禁用对应的算法子内核或例程。 
位掩码具体含义如下：  
**FastTrack (5-Digit Configuration)**  
    1xxxx : ORB feature extraction acceleration on GPU.  
    x1xxx : Stereo feature matching optimization on GPU.  
    xx1xx : Local map points search acceleration on GPU.  
    xxx1x : Camera pose estimation acceleration on GPU.  
    xxxx1 : Tracking pose optimization on/off toggle.  

**TurboMap (4-Digit Configuration)**  
    1xxx : Map-point triangulation search acceleration on GPU.  
    x1xx : Map-point fusion acceleration on GPU.  
    xx1x : Redundant keyframe culling optimization on CPU.  
    xxx1 : Local Bundle Adjustment (LBA) solver execution on GPU.  

**FastLoop (6-Digit Configuration)**  
    1xxxxx : Merged Sim3 projection search across covisible keyframes for loop-candidate verification on GPU.  
    x1xxxx : Multi-keyframe (up to 3) common-region consistency check across the candidate's covisible keyframes on GPU.  
    xx1xxx : Loop fusion window and duplicate map-point merging on GPU.  
    xxx1xx : Low-level Sim3 projection-search kernel acceleration on GPU.  
    xxxx1x : Pose Graph Optimization (PGO) / Essential Graph backend engine on GPU.  
    xxxxx1 : Global Full Inertial Bundle Adjustment (GBA) solver execution on GPU (falls back to a PCG iterative solver instead of the direct cuDSS solver once the map exceeds 200 keyframes).

更多具体操作可详见https://github.com/sfu-rsl/Nitro-SLAM/blob/main/README.md  

## 五、一点个人总结

我个人感受比较深的一点是，对于GPU加速，我们不能单一只看某个模块的计算给它并行化加速就完事了，还需要考虑到 CPU-GPU的 数据传输成本。这也是FastTrack、TurboMap 与 FastLoop 三项工作都很重视的一点。如果每次执行 GPU 计算前后都需要在 CPU 内存和 GPU 内存之间传输大量数据，那么数据搬运、内存组织和同步等待可能会抵消 GPU 并行计算带来的收益。

我们今后自己去实现一些GPU加速时，也可以从Nitro-SLAM(FastTrack、TurboMap 与 FastLoop)中参考学习一些基本原则：  
    只将计算量较大且适合并行化的部分放到 GPU；  
    尽量减少 CPU-GPU 之间的往返传输；  
    对可以复用的数据，尽可能保留在 GPU 内存中；  
    对必须传输的数据，批量传输并且只传输实际需要的字段；  
    对传输代价过高而计算收益有限的部分，保留在 CPU 上；  
    在重新组织计算流程时，同时考虑数据依赖、同步和传输开销。  



---

**参考资料**
- FastTrack 论文：[arXiv:2509.10757](https://arxiv.org/abs/2509.10757) ｜ 代码：[github.com/sfu-rsl/FastTrack](https://github.com/sfu-rsl/FastTrack)
- TurboMap 论文：[arXiv:2511.02036](https://arxiv.org/abs/2511.02036) ｜ 代码：[github.com/sfu-rsl/TurboMap](https://github.com/sfu-rsl/TurboMap)
- FastLoop 论文：[arXiv:2603.17201](https://arxiv.org/abs/2603.17201) ｜ 代码：[github.com/sfu-rsl/FastLoop](https://github.com/sfu-rsl/FastLoop)
- Graphite 论文：[arXiv:2509.26581](https://arxiv.org/abs/2509.26581) ｜ 代码：[github.com/sfu-rsl/graphite](https://github.com/sfu-rsl/graphite)  
- Nitro-SLAM 代码：[github.com/sfu-rsl/Nitro-SLAM](https://github.com/sfu-rsl/Nitro-SLAM)
- 加拿大西蒙菲莎大学Reliable Systems Lab实验室github主页：[github.com/sfu-rsl](https://github.com/sfu-rsl)


---

我是第一个fork和star这个Nitro-SLAM仓库的，这两天可能因为我文章的影响陆续有十几个star了，作者在readme里面加了一条警告，说目前还没有开发完成。    
![输入图片说明](picture/202609032058.png)