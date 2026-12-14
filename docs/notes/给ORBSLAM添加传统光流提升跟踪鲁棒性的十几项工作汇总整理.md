# 给ORBSLAM2/3添加传统光流提升跟踪鲁棒性的十几项工作汇总整理 

对于ORBSLAM在运动/晃动场景下易跟丢的其中一个解决思路是加上传统光流，这里的传统光流主要指LK光流，基于深度学习的光流我会另外再谈。最典型的我们可以看vinsfusion，在无人机上时，我们把无人机机头猛转个180度，vinsfusion还是依旧稳定的，没有说出现跟丢啥的，那如果换成ORBSLAM，可能早就因为匹配点数不足导致跟踪失败了。这里面的原因就在于ORBSLAM前端是基于特征点提取+描述子匹配的方式，特别是基于恒速模型的投影匹配（当然不仅限于此），而vinsfusion的前端是特征点提取+光流跟踪的方式。  

原始ORBSLAM2/3的帧间匹配方式——基于恒速模型投影匹配是个bug，而且还限制搜索半径，相机帧才刚进来呢，哪来准确位姿呢，后面等你匹配上才好估计相机帧准确位姿呀，你偏偏还要位姿估计得准才匹配得上，但是你匹配上就是为后面估计位姿服务的呀！卡bug了，这个方法是有缺陷的。  
投影匹配本身还有个限制呢，就是需要上一帧参与匹配的特征点得是已经和地图点关联了的特征点，而光流跟踪没有这个限制，不管特征点有没有和地图点关联，有可以正常跟踪，当然已经和地图点关联的特征点可以通过投影的方式加速光流跟踪（后面有详细讲），所以光流跟踪的特征点选择面就比投影匹配广。  
投影匹配只能选上一帧那些和地图点关联的特征点，而上一帧和地图点关联的特征点只能来自于和上上帧或者局部关键帧里已经地图点关联的特征点匹配上的特征点，单目模式时，那这种情况下靠帧间的投影匹配和局部地图跟踪的投影匹配产生不了新的地图点，也就是整个跟踪线程产生不了新地图点（双目或者RGBD模式可以在跟踪线程的局部地图跟踪之后创建关键帧时创建新的地图点，但是也只能下一帧才能开始用，改变不了当前帧的帧间匹配点数和局部地图跟踪匹配点数，我的场景则是很多时候只能单目），而且跟踪线程的投影匹配严重依赖于地图点，单目相机视角一旦晃到一个已有地图点少的区域，你就算视野里再多特征点，可以拿出来匹配的特征点或者地图点就是很少！新的地图点还依赖于局部建图线程去匹配多个共视关键帧中没有和地图点关联的特征点再去三角化得到，但是，可能来不及了，当前帧都匹配点不足跟丢了你后面再新建出地图点那也是跟丢了，也就是帧间匹配环节跟丢了，当然基于恒速模型的投影匹配跟丢了ORBSLAM还有参考关键帧跟踪，以及后续还有局部地图跟踪，这个我们在后续文章再聊，因为光流呢主要就是解决帧间跟踪的跟丢问题，所以这里就主要说下原始ORBSLAM2/3的帧间匹配方式——基于恒速模型投影匹配的问题所在。            
                               
可以看到光流跟踪就不存在投影匹配那么多限制了，所以借助光流是一个很好的解决ORBSLAM运动/晃动场景下易跟丢的一个解决思路，当然主要是解决帧间也就是连续两帧之间的跟丢问题，ORBSLAM2/3的跟踪线程有多个环节，其中某个环节出问题都可能造成跟丢，当然最先最突出的就是这个帧间投影匹配的跟丢了。  
我最开始想解决ORBSLAM的跟丢问题，也是想加光流，但是ORBSLAM的体系又决定了，不能完全都用光流，而不计算描述子了，ORBSLAM的整个体系是不允许这样的，不计算描述子的话没法实现中长期的数据关联，ORBSLAM的核心优势后端的共视图优化就没法进行，数据只能短期关联的话，那后端一般就是滑窗的形式，只能短期关联也是滑窗的缺点。          
而光流法呢如果一直跟，跟踪的点也会越来越少，也需要定期新增提取特征点。这个是用传统光流时需要注意的地方。           

所以我们如何既借助光流提升跟踪鲁棒性，又保留描述子计算从而保留ORBSLAM的体系和其优越性呢。  

我们看看大家做了哪些工作，其实大家在这方面做了不少工作，我个人收集的就有十几个之多，包括论文，专利，代码仓库，年份最早的2019年最新的2026年，而且发现自己原先思考过的一些思路别人也都做出来了，看来大家被ORBSLAM的基于恒速模型投影匹配困扰很久了，当然可能还不仅限于基于恒速模型投影匹配，还可能有局部地图跟踪的投影匹配等等..    

其中代码仓库我是在github通过搜索关键词ORB SLAM LK 或者ORB SLAM flow，找到了目前能找到的一些融合了传统光流的ORBSLAM2/3的开源代码工程。  

当然本文整理的是加入传统光流的工作，不含加入深度学习的光流的，这个我们另外再谈。        

整理下来，这些工作可以大略分下面几种    

第一种是光流跟踪和ORB特征点提取描述子计算会同时进行的。    
比如ORB-SLAM3-LK-Repeatability、DF-ORB-SLAM、ORB-SLAM3AB，这三者思路各不相同，但都值得学习参考。这类工作的原始初衷就是真正的为了减少跟丢，提升跟踪鲁棒性，所以我初期自己探索时想到的一些方法就和这里面的一些工作不谋而合，ORB-SLAM3-LK-Repeatability（对比光流跟踪和恒速模型投影匹配的效果，哪个好就用谁）和DF-ORB-SLAM（先用光流跟踪，然后在光流跟踪得到的像素点附近区域进行特征点搜索匹配）这两个工作的思路我自己之前就考虑到过。也怪不得ORB-SLAM3-OF采用和DF-ORB-SLAM类似的思路。光流和ORB特征点提取描述子计算同时进行这种方式从代码改动的角度来看，改动量和难度都会小一些，但有可能会增加计算消耗。       

那有没有能在不增加计算量的情况下加入光流呢，有的，我们看一下第二种。  

第二种也是数量最多的方式，非关键帧采用光流进行跟踪，关键帧进行特征点提取和描述子计算。    
比如OV²SLAM、ORB-SLAM2S、FastORB-SLAM、orbslam2-with-LK-optical-flow、orbslam2-with-KLT、LK-ORB-SLAM、LK-ORB-SLAM2、LK-ORB-SLAM3     
其中LK-ORB-SLAM2是非匹配帧用光流，匹配帧提取特征点并计算描述子，但我感觉实质还是非关键帧采用光流进行跟踪，关键帧进行特征点提取和描述子计算。  

这类工作他们的原始初衷大多是加入光流后可以减少描述子计算从而降低计算量，减少计算消耗，增强实时性。但也无意中符合我们为了提升跟踪鲁棒性而加入光流的思路。但他们有的工作还是保留的关键帧之间的投影匹配，所以还是有可能出现跟丢的风险，但是由于他们占大多数的非关键帧是采用的光流跟踪，有的还是所有帧都连续的光流跟踪（比如OV²SLAM），所以整体特别是帧间跟踪的跟踪鲁棒性理论上是比原始的ORBSLAM2/3要强些的（不过我需要说明这类工作论文里大多没有做跟踪鲁棒性的对比实验，这是我基于理论分析推导的结论）。           

它们具体比较典型的一种做法是（以orbslam2-with-LK-optical-flow、orbslam2-with-KLT、LK-ORB-SLAM为例，当然这三个本质是一个），普通帧改为光流跟踪后后面的局部地图跟踪也就跳过了，普通帧的位姿通过pnp得到，关键帧的帧间的投影匹配也是和上一关键帧进行了，不是上一帧，关键帧也会进行局部地图跟踪。而且判断是否作为关键帧还考虑到了光流跟踪会越跟越少的情况，当跟踪的点数少于一定值时，会触发新建关键帧，这是非常好非常妙的一点，既融入了光流又正好把单纯光流跟踪的问题解决（OV²SLAM也是这么新建关键帧的）。   

有个细节需要注意，原始的ORBSLAM2/3是在局部地图跟踪完成之后才判断一帧是否是关键帧，对于上述普通帧改为光流跟踪，关键帧进行ORB特征点提取和描述子计算的工作，有的可能需要把这个关键帧判断提前了，具体可以参看orbslam2-with-LK-optical-flow工作，我在下面有具体分析。    

还有比较特殊的一个是A-ORB-SLAM2，没法把它纳入上面两种，这也是一个专门为了减少跟丢、提升跟踪鲁棒性的工作，它前端所有帧是不间断地光流跟踪，但每帧特征点都有对应描述子，帧间跟踪部分有点和vinsfusion类似，但是它比vinsfusion前端多一点，就是光流跟踪点数不够新增特征点时会计算描述子而vinsfusion不会计算描述子，它通过光流跟踪点继承描述子的方式使得每帧特征点都有对应描述子，关键帧是后面再判断选取，选取关键帧时就不用再专门提取特征点或者计算描述子了。它甚至写了一个基于光流的局部地图跟踪，虽然实际没有启用，但我也是很佩服，说明作者花了心思，想实现全面的光流跟踪。         

还有的在ORBSLAM里加传统光流是用于动态点过滤（如FFD-SLAM、NGD-SLAM），这个和本文主题不符合就不专门说了。      

对于上述工作，从减少跟丢，增强跟踪鲁棒性的角度出发，我首先推荐第一种方式，也就是光流跟踪和ORB特征点提取描述子计算会同时进行的这几种工作，他们是真正为了提升跟踪鲁棒性而设计，但可能会增加计算消耗，如果说我们计算平台算力有限，想平衡计算消耗，同时加入光流增加跟踪鲁棒性，那么可以参考第二种方式，也就是非关键帧采用光流进行跟踪，关键帧进行特征点提取和描述子计算。      

这里面还值得提的一点是，在ORB-SLAM3-LK-Repeatability，OV²SLAM，A-ORB-SLAM2以及后面提到的Feature Matching Combining Variable Velocity Model with Reverse Optical Flow论文里有一个共同的操作就是，在光流跟踪时，如果特征点和3D地图点绑定了，由于已知特征点对应的3D点在世界坐标系下的坐标，因此先使用匀速运动模型估计当前帧的初始位姿，然后将特征点对应的3D点投影到当前帧，作为该特征点（上一帧的）在当前帧的光流跟踪初始位置，使LK在该位置附近迭代搜索更准确的对应像素，这样可以减少LK光流跟踪的计算量、提高实时性（相比于直接把特征点在上一帧的像素坐标作为当前帧的光流跟踪初始位置而言）。因为LK将光度误差最小化写成一个关于特征点位置的非线性最小二乘问题，并通过局部一阶线性化迭代求解，因此，它属于局部迭代优化，初始位置决定了线性化所处的位置，并直接影响收敛速度、收敛范围以及最终能否找到正确匹配。  
而ORBSLAM2/3里面帧间跟踪时的基于恒速模型的投影匹配，也是只能拿那些已经和3D地图点绑定了的2D特征点进行投影匹配，那些上一帧中尚未关联地图点的新检测特征点不参与该投影匹配过程，可以正好就利用ORBSLAM2/3里面已经给你选好的和3D地图点绑定了的2D特征点，去投影然后加速光流跟踪，ORB-SLAM3-LK-Repeatability和A-ORB-SLAM2在代码实现上就用到了这一点。    
同时光流也可以直接用上一帧的2D特征点像素位置作为其在当前帧中的2D特征点初始位置进行光流跟踪，因此也可以覆盖那些尚未关联地图点的特征点，所以帧间光流跟踪时可以把上一帧2D特征点分为两种进行处理，一种是和3D地图点绑定了的2D特征点，一种是没3D地图点绑定的2D特征点，OV²SLAM和A-ORB-SLAM2也正是帧间光流跟踪时把上一帧特征点分为两种进行处理的，ORB-SLAM3-LK-Repeatability则是帧间光流跟踪时只处理和地图点关联的特征点，没有跟踪未和地图点关联的特征点。另外A-ORB-SLAM2还借助这个基于投影的光流跟踪实现了一个光流版的局部地图跟踪。                     

对于ORBSLAM2和ORBSLAM3的跟踪线程流程不熟悉的可以看下面流程图，熟悉ORBSLAM2/3的跟踪线程的基本流程是看明白这些工作的前提。  
（截图自《视觉惯性SLAM：理论与源码解析》）  
![输入图片说明](picture/202610020732.png)  
![输入图片说明](picture/202609181013.png)     


下面我们依次来看下这十几项工作，其中一些代码方面的工作就会分析得相对细致一些，比如orbslam2-with-LK-optical-flow 和 A-ORB-SLAM2，还有ORB-SLAM3-LK-Repeatability以及OV²SLAM。这里面的A-ORB-SLAM2和OV²SLAM我自己有亲自部署并在ROS上跑过。    
同时说明下在这些代码工作里面，除了OV²SLAM外都是在ORBSLAM2/3的基础上小改而来，OV²SLAM则是继承了ORBSLAM2很多经典设计，但是也做了较大重构，但它融合光流的思想还是值得参考和学习的。       
![输入图片说明](picture/202610062345.png)


## ORB-SLAM3-LK-Repeatability（代码）   
https://github.com/BotongLiu1993/ORB-SLAM3-LK-Repeatability   
2026年的工作    
1个star，因为比较新，几周前才上传的代码    
对应的在审稿的论文是  
Verified Competing-Hypothesis Motion Prediction with Lucas-Kanade Optical Flow for Robust Tracking in ORB-SLAM3: A Repeated-Run Study   
基于Lucas-Kanade光流的经验证竞争假设运动预测及其在ORB-SLAM3鲁棒跟踪中的应用：一项重复运行研究 

摘要（来自https://peerj.com/reviewer-match/146737#1）：  
Visual simultaneous localization and mapping (SLAM) is a core perception module for autonomous robots, drones, and augmented-reality devices, and ORB-SLAM3 is among the most widely used open-source implementations. In its tracking front-end, a constant-velocity motion model supplies the initial pose for most frames. The assumption fails under fast and aggressive motion, and because SLAM pipelines are randomized, repeated runs of the same sequence can yield qualitatively different outcomes. Using a Lucas–Kanade (LK) optical-flow motion prior as a diagnostic probe, we first show that naively replacing the motion model is ineffective. It is statistically neutral on smooth sequences, degrades under unverified outdoor flow (+15.7% mean absolute trajectory error (ATE) on KITTI odometry sequence 00, not significant, n = 3), and can silently diverge. We then convert these negative results into a method: a verified, competing-hypothesis motion prior that (i) generates LK pose hypotheses from forward–backward- and NCC-verified optical flow only when the motion model is weak; (ii) adopts the LK seed only when it wins a projection-matching competition, which guarantees no degradation at the seed level; and (iii) falls back to the motion-model seed when the LK-seeded optimization collapses. Under a repeated-run protocol (n = 3–12, exact two-sided permutation tests) on TUM RGB-D, EuRoC MAV, and KITTI odometry benchmarks, the method reduces mean ATE on TUM fr1_desk by 28.3% (0.0238 → 0.0170 m, p = 0.004), eliminates all degraded runs (2/12 → 0/12), and cuts run-to-run variability (coefficient of variation 46% → 2%). On fr1_floor the improvement is directional (−35.1%, p = 0.169), with degraded runs reduced from 7/12 to 3/12. On stereo-only EuRoC it is directionally better on V1_01 (−18.1%) and V1_03 (−43.2%), and it reduces the baseline path-length scale drift from 7–16% to 5–6%, although these differences are not significant. All remaining smooth control sequences (TUM fr2/fr3 and six KITTI sequences) are statistically neutral, and the outdoor degradation of the naive baseline disappears (KITTI 00: +0.8%, p = 1.000). The median per-frame cost is 0.9–2.0 ms (3.5–6 ms on triggering frames) and is configurable. Beyond the method, the study contributes a reproducible repeated-run evaluation protocol, with archived code and data, for comparing visual-SLAM tracking variants.   

摘要翻译：  
SLAM 是自主机器人、无人机和增强现实设备中的核心感知模块，而 ORB-SLAM3 是目前应用最广泛的开源实现之一。在其跟踪前端中，恒速运动模型为大多数帧提供初始位姿。然而，在快速、剧烈运动条件下，该假设容易失效；同时，由于 SLAM 算法流程中存在随机性，对同一序列进行重复运行，可能出现不同的运行结果。

本文首先将 Lucas–Kanade（LK）光流运动先验作为一种诊断手段，发现简单地用光流替代原有运动模型并不能有效改善跟踪性能。在平滑序列上，该方法在统计上没有显著差异；在未经验证的室外光流条件下反而会导致性能下降，例如在 KITTI 里程计数据集序列 00 上，平均绝对轨迹误差（ATE）增加了 15.7%（差异不显著，(n=3)），并且还可能出现难以察觉的跟踪发散问题。

在此基础上，本文基于上述不理想的实验结果提出一种新的方法：经过验证的竞争假设运动先验（verified, competing-hypothesis motion prior），具体包括三个方面：

1. 仅当恒速运动模型较弱时，才根据经过前向–后向一致性（forward–backward）和归一化互相关（NCC）验证的光流生成 LK 位姿假设；
2. 只有当 LK 位姿在投影匹配竞争（projection-matching competition）中胜出时，才采用 LK 生成的初始位姿，从而保证在初始位姿层面不会造成性能退化；
3. 当以 LK 初始位姿启动的优化过程发生崩溃时，则回退至恒速运动模型生成的初始位姿。

在 TUM RGB-D、EuRoC MAV 和 KITTI 里程计基准数据集上，采用重复运行评估协议（(n=3\sim12)，精确的双侧置换检验），实验结果表明：在 TUM fr1_desk 序列上，该方法将平均 ATE 降低了 28.3%（由 (0.0238) m 降至 (0.0170) m，(p=0.004)），并消除了所有退化运行（由 2/12 降至 0/12），同时显著降低了不同重复运行之间的结果波动，变异系数（CoV）由 46% 降至 2%。

在 fr1_floor 序列上，性能提升具有方向性（降低 35.1%，(p=0.169)），退化运行次数由 7/12 降至 3/12。在仅使用双目的 EuRoC 数据上，该方法在 V1_01 和 V1_03 序列上的表现也呈现改善趋势，ATE 分别降低 18.1% 和 43.2%；同时，基线方法的路径长度尺度漂移由 7–16% 降低至 5–6%，但这些差异均未达到统计显著性。

其余所有平滑控制序列（TUM fr2/fr3 以及 KITTI 的 6 个序列）上的结果在统计上均无显著变化，同时，原始 LK 基线方法在室外场景中的性能退化现象也消失了（KITTI 00：+0.8%，(p=1.000)）。

该方法的单帧中位计算开销为 0.9–2.0 ms，对于触发 LK 光流的帧，计算开销为 3.5–6 ms，并且这一开销可以根据需要进行配置。

除所提出的方法之外，本文还贡献了一套可复现的重复运行评估协议，并提供归档的代码和数据，用于系统比较不同视觉 SLAM 跟踪方案的性能。
  
  
>说明一下，上面所说的变异系数（Coefficient of Variation，CoV）是统计学中用于衡量数据相对离散程度的指标，表示标准差相对于均值的大小，通常定义为标准差与均值之比，也常以百分比表示。变异系数越小，说明多次实验结果相对于其平均值的波动越小，结果的重复性和稳定性越好；反之，变异系数越大，则表明实验结果波动越明显。

仓库README( https://github.com/BotongLiu1993/ORB-SLAM3-LK-Repeatability/blob/main/README.md )里也有许多介绍信息推荐看看。

下面是我结合代码的一些分析：    
**ORB-SLAM3-LK-Repeatability** 就是针对的针对第一阶段跟踪的基于恒速模型的投影匹配，核心是在 ORB-SLAM3 原有恒速模型跟踪不可靠时，引入 LK 光流提供一个备用的位姿估计。具体来说，它先利用恒速模型预测当前帧位姿并将地图点投影到当前图像，得到特征点的预测位置，再以此作为 LK 光流的初始位置进行跟踪，并通过前向–后向一致性和 NCC 检查筛选可靠的光流结果。随后利用这些结果通过 PnP 得到 LK 位姿，并将 LK 位姿与恒速模型估计位姿分别进行投影匹配，根据得到的有效匹配特征点数进行比较，选择有效匹配特征点数更多的位姿和其对应匹配结果，从而提高快速运动情况下的跟踪鲁棒性。
ORB-SLAM3-LK-Repeatability并未替换 ORB-SLAM3 原有的 ORB 特征提取、投影匹配、位姿优化和局部地图跟踪流程，而是在 `Tracking::TrackWithMotionModel()` 中引入基于 Lucas–Kanade 光流的备用位姿估计，并与恒速模型估计的位姿进行比较，选择投影匹配特征点数更多的位姿。  

![输入图片说明](picture/202610071040.png)

对于每个正常跟踪帧，系统首先按照原始 ORB-SLAM3 流程利用恒速模型预测当前位姿，并通过 `SearchByProjection()` 将上一帧中的地图点投影到当前图像中进行 ORB 描述子匹配。当恒速模型获得的匹配数量低于默认阈值 200 时，认为当前运动模型较弱，此时才额外启动 LK。LK 以上一帧中已有地图点对应的特征点作为跟踪对象，最多选择 400 个响应值较高的特征点，并利用恒速运动模型预测当前帧的相机位姿。对于上一帧中与地图点关联的特征点，首先将其对应的三维地图点由世界坐标系变换到当前帧相机坐标系，再利用相机内参将其投影到当前图像平面，得到该特征点在当前帧中的预测像素位置，并将该位置作为 LK 光流跟踪的初始位置。在此基础上，LK 通过最小化局部图像块的光度误差进一步迭代优化特征点在当前帧中的实际位置，不是直接把特征点在上一帧的像素坐标作为当前帧光流跟踪的初始位置，这个做法在OV²SLAM和A-ORB-SLAM2里都有使用，可以降低计算量，提升实时性。  

为了避免 LK 错误匹配直接影响系统，工程对光流结果进行两级验证：首先采用前向–后向一致性检查检查，要求前后向跟踪误差低于1.5像素；随后利用局部图像块的 NCC 相似度进行进一步筛选，默认阈值为 0.75。在获得可靠的 2D-3D 对应后，使用 PnP-RANSAC 估计 LK 位姿。
前向–后向一致性检查说明：前向–后向一致性检查是一种用于判断光流匹配结果是否可靠的方法。对于上一帧中的特征点，首先通过 LK 光流将其从上一帧向前跟踪到当前帧，得到当前帧中的对应位置；随后，再以该对应位置为起点，通过 LK 光流从当前帧反向跟踪回上一帧，得到一个反向预测位置。最后，将反向预测位置与特征点在上一帧中的原始位置进行比较，并计算两者之间的像素距离。若该距离较小，说明特征点经过上一帧 → 当前帧 → 上一帧的双向跟踪后能够基本回到原始位置，表明该光流匹配具有较好的一致性和可靠性；反之，若前向–后向误差较大，则说明该匹配可能存在误跟踪、遮挡或光流估计不准确等问题，应将其剔除。     

得到 LK 位姿后，系统并不会直接将 LK 光流对应关系送入最终位姿优化，而是使用 LK 位姿重新执行 ORB-SLAM3 原有的 `SearchByProjection()`，根据最终能够获得的 MapPoint 投影匹配数量，与恒速模型对应的匹配结果进行对比。只有当 LK 位姿获得的投影匹配数量严格多于恒速模型时，才采用 LK 作为后续 `PoseOptimization()` 的初始位姿；否则恢复原来的恒速模型结果。

此外，工程还增加了优化后的异常检测机制。当 LK 位姿被采用后，如果后续位姿优化导致地图内点数量骤降，而原恒速模型仍具有足够的匹配，则重新使用恒速模型作为初值执行位姿优化。

ORB-SLAM3-LK-Repeatability的核心思想可以概括为：恒速模型负责正常情况下的快速位姿预测，LK 光流仅在恒速模型匹配较弱时作为备用位姿假设，通过光流验证、PnP、两种位姿假设的投影匹配结果比较以及优化后的异常检测与回退，选择更可靠而且能够获得更多有效匹配特征点的位姿。其本质并不是使用 LK 替代 ORB 特征匹配，而是利用 LK 提供一个更符合当前图像实际运动的候选位姿，从而提高 ORB-SLAM3 在快速运动情况下的位姿估计与跟踪鲁棒性。  

需要注意的是，该方法主要应用于 ORB-SLAM3 未启用或尚未完成 IMU 初始化的跟踪模式。当系统完成 IMU 初始化并进入正常惯性跟踪后，LK 竞争机制不会继续执行，而是由 IMU 预测作为主要的位姿先验。因此，该仓库的实验主要集中在非 IMU 配置上，包括 TUM RGB-D、KITTI Stereo 和 EuRoC Stereo-only 数据集，并未系统评估 LK-v2 与 ORB-SLAM3 完整视觉惯性模式结合后的效果。  




同时我再基于仓库的README补充说明下  
这个仓库本身并没有把完整 ORB-SLAM3 源码放进去，README 明确要求先下载标准 ORB-SLAM3，然后这个仓库：  
patch/ 中包含最终的 Tracking_v2.cc/.h 和 .patch 文件，用于修改 ORB-SLAM3 的跟踪模块；  
build/ 中提供 deploy_v2.sh 部署脚本；  
run/ 中提供 TUM、KITTI、EuRoC 等实验运行脚本；    
eval/ 用于 ATE、统计检验和结果绘图；   
另外还有数据集说明、实验结果、补充材料和可选 Docker 配置。  
实际使用时需要先单独下载并编译官方 ORB-SLAM3，然后下载本仓库并运行 build/deploy_v2.sh，由该脚本先保存当前版本以及 ORB-SLAM3 原始版本的代码备份，再将 Tracking_v2.cc/.h 等 LK-v2 修改部署到 ORB-SLAM3 源码中，并重新编译相应程序；之后按照 README 的要求准备 TUM RGB-D、EuRoC、KITTI 等数据集，最后即可通过 run/ 中的脚本运行 LK-v2 实验。       


## DF-ORB-SLAM（代码）
https://github.com/834810269/DF-ORB-SLAM  
2020年  
36个star  
DF-ORB-SLAM 基于 ORB-SLAM2 更改，在帧间跟踪阶段引入 LK 光流。首先利用 LK 光流跟踪上一帧的 ORB 特征点，预测其在当前帧中的位置；随后以光流预测位置为中心，在局部邻域内搜索当前帧的 ORB 特征点，并通过描述子完成特征匹配。同时利用基础矩阵 RANSAC 对光流跟踪结果进行几何一致性筛选，并进一步利用极线约束剔除错误匹配。对于已经关联地图点的特征，匹配结果直接继承其地图点；对于尚未关联地图点的特征，则继续保留帧间跟踪关系。它是在RGBD模式下做的改动。  

这个思路我曾经也考虑到过，没想到已经有人很早就实现了，在基于恒速模型的投影不准的情况下，光流预测的位置反倒可能准一些，这么搜索的匹配结果可能就好一些。    

这个仓库虽然没有对应论文，但是有一些和其思路相近的论文，下面列出四个简单介绍一下。     

### Research on image feature matching algorithm based on feature optical flow and corner feature（论文） 
基于特征光流与角点特征的图像特征匹配算法研究     
重庆理工大学现代光电检测技术与仪器重庆市重点实验室, 2020。   

摘要翻译:  
图像特征匹配是视觉里程计中的重要组成部分。为了提高视觉里程计中特征点匹配的准确性，本文提出了一种结合金字塔特征光流与角点特征的图像特征匹配算法。首先，采用定向 FAST 与旋转 BRIEF（ORB）算法快速提取图像特征点。其次，利用局部特征窗口计算图像特征点的位移向量，并采用金字塔 Lucas–Kanade（LK）特征光流对特征点进行跟踪。随后，为解决匹配对齐和特征点丢失问题，采用 K 近邻半径搜索作为特征过滤器，以去除混淆匹配。最后，引入随机采样一致性（RANSAC）算法消除冗余误匹配，从而提高匹配率。实验数据对比表明，所提出的算法能够获得较高的匹配率。与传统 ORB 特征匹配算法相比，该算法在实时性和图像特征匹配精度方面均有显著提升。   

它提出一种将金字塔特征光流与角点特征相结合的图像特征匹配算法： 

$$
\text{ORB特征点}
\rightarrow
\text{金字塔LK光流}
\rightarrow
\text{K近邻半径搜索匹配与过滤}
\rightarrow
\text{RANSAC}
$$

它是先提取 ORB 特征，然后使用金字塔 Lucas–Kanade 光流跟踪特征点，根据光流结果缩小匹配范围，再使用K近邻(K-Nearest Neighbors，KNN)半径搜索进行匹配，并根据匹配结果进行过滤，最后利用 RANSAC 去掉误匹配，这和 DF-ORB-SLAM 非常接近：

$$
\text{ORB特征点}
\rightarrow
\text{LK 预测}
\rightarrow
\text{局部ORB特征点搜索匹配}
\rightarrow
\text{RANSAC}
$$

当然这篇论文只是讲特征匹配算法，不是一个SLAM。  


### Monocular Visual-Inertial Odometry with an Unbiased Linear System Model and Robust Feature Tracking Front-End（论文）  
单目视觉-惯性里程计：采用无偏线性系统模型与鲁棒特征跟踪前端  
2019 北航  
提出一种使用描述子辅助光流进行特征跟踪的稀疏视觉前端。
这篇我就不放摘要了，因为它不是重点，重点见下面   

论文中说：   
由于基于滤波器的后端容易受到特征匹配离群点的影响，因此我们设计了一个由描述子辅助的光流跟踪前端来解决这一问题。该修改只需要增加可以忽略不计的额外计算量。  

视觉前端显然在 VIO 中发挥着重要作用。通常可以将视觉前端分成两类。基于特征的方法使用描述子在相邻图像之间匹配特征 [6]；而直接法则通过最小化光度残差来完成数据关联 [5,25]。稀疏光流跟踪是一种高效的直接方法，并被广泛采用 [2,23,24]。它能够达到亚像素精度，但与基于特征描述子的匹配相比，其离群点更多 [29]。基于优化的后端可以在迭代过程中消除离群点 [30]。而基于滤波的后端在只进行一次更新时则容易受到离群点的影响 [23]。使用迭代更新方案可以缓解这一问题，但会引入额外的计算量 [31]。  

通过分析已经匹配和未匹配特征点的 ORB 描述子距离的统计特性，我们提出了一种新的描述子辅助稀疏光流跟踪技术。该技术可以提高特征跟踪的鲁棒性，同时几乎不会增加计算复杂度。  

论文的 5. ORB 描述子辅助的光流前端 一节里说：    
一些 VIO 使用不同类型的特征描述子来完成特征提取和匹配 [1,6,30]。相比之下，其他方法选择光流特征跟踪作为前端，因为与基于描述子的方法相比，光流的耗时更少 [2,23,24]。然而，光流跟踪中的错误匹配多于基于描述子的方法，而且即使经过随机采样一致性（RANSAC）等算法消除后，仍然可能存在错误匹配。基于滤波的 VIO 对特征离群点非常敏感，因为与基于优化的方法不同，它们不会在迭代过程中逐渐消除离群点。残留的错误匹配会参与测量更新，从而可能使估计性能下降，甚至导致系统失败。因此，对于基于滤波的 VIO，需要一个鲁棒的前端才能获得稳定性能；同时，实时系统又要求数据关联过程足够快速。

Yang 等人 [29] 曾使用稀疏光流算法改进 ORB-SLAM [38]。其核心思想是利用光流跟踪结果校正 ORB 特征的图像坐标，从而获得亚像素精度。本文提出的方法有所不同：我们首先利用光流执行快速跟踪，然后计算匹配特征对成员之间的描述子距离，并据此判断它们是否构成良好匹配。

目前存在大量特征描述子算法。本文选择 ORB 描述子主要基于以下两个原因：

1. ORB 描述子是二进制字符串，因此两个描述子之间的距离可以表示为汉明距离，而且能够高效计算。
2. 在实时应用中，相邻图像之间的旋转通常比较小，因此描述子对于旋转不变性的要求并不高。


### Feature Matching Combining Variable Velocity Model with Reverse Optical Flow（论文） 
将可变速度模型与反向光流相结合的特征匹配方法  
2022年 南京信息工程大学自动化学院  
摘要翻译：  
基于恒速度模型的 ORB-SLAM2 在物体进行变速运动时，很难准确确定地图点重投影后的搜索窗口，从而容易产生错误匹配，进而导致位姿估计不准确甚至跟踪失败。
针对上述问题，本文提出了一种将可变速度模型与反向光流方法相结合的特征点匹配方法。首先，将恒速度模型扩展为一种新的可变速度模型，并利用该可变速度模型为反向光流方法提供初始像素位移。随后，根据反向光流方法得到的结果，准确确定特征点的搜索范围，从而提高特征匹配的准确性和可靠性，并增强帧间跟踪效果。
最后，本文基于 RGB-D 相机采集的 TUM 数据集进行了实验。实验结果表明，该方法可以降低SLAM系统的跟踪失败概率，并提高定位精度。与传统 ORB-SLAM2 相比，该方法在 TUM 数据集各序列上的测试误差均有明显降低，在最佳情况下，其均方根误差仅为原系统的 63.8%。    

![输入图片说明](picture/202610081237.png)

论文中说：  
本文提出了一种将可变速度模型与反向光流方法相结合的特征点匹配算法。

在其跟踪线程中，本文基于 ORB-SLAM2 框架提出可变速度模型，利用连续三帧图像之间的位姿变换关系，并结合光流方法实现特征点匹配。  
我说明一下，这连续三帧是利用连续三帧的位姿变换估计帧间运动及其变化趋势，从而建立可变速度运动模型，并预测下一帧的初始位姿，不是说光流跟踪用连续三帧。

首先，计算初始像素平移量，并将其作为反向光流方法的初始值。该初始像素平移量可以通过以下方式得到：将可变速度模型估计得到的初始投影坐标与对应上一帧特征点的坐标进行相减。

然后，基于反向光流方法，通过最小化灰度误差并估计最优像素平移量，计算特征点在真实场景中的投影坐标。

最后，以投影坐标为中心，在一个圆形区域内寻找最佳匹配点，从而缩小匹配点搜索范围，提高特征点匹配的准确性和可靠性，进而估计更加准确的位姿，并进一步改善两帧之间的跟踪效果。


个人简单总结一下，这篇论文在 ORB-SLAM2 的跟踪线程中，将原有的恒速运动模型改进为基于连续三帧位姿变化的可变速度模型：利用连续三帧之间的位姿变换及其差异估计运动变化趋势，从而预测下一帧的初始位姿；随后利用该初始位姿将上一帧特征点对应的3D地图点投影到当前帧，得到特征点在当前帧中的初始像素位置，并以该位置作为光流迭代的初始值。接着，针对上一帧特征点周围的 \(8\times8\) 图像块建立基于灰度一致性的最小二乘问题，通过 Gauss–Newton 迭代优化像素位移 \((\Delta x,\Delta y)\)，从而获得更加准确的上一帧特征点在当前帧中的位置；然后以该位置为中心确定局部圆形搜索区域，并利用 ORB 描述子距离在该区域内寻找最佳匹配特征点，最后基于获得的特征匹配通过最小化重投影误差优化当前帧位姿。由此，该方法利用光流对运动模型给出的粗略投影位置进行进一步精确修正，从而缩小特征匹配的搜索范围并提高匹配的准确性。

它的这个光流跟踪的操作，其实就是前面说的在ORB-SLAM3-LK-Repeatability，OV²SLAM，A-ORB-SLAM2里都有的操作，在光流跟踪时，如果特征点和3D地图点绑定了，由于已知特征点对应的3D点在世界坐标系下的坐标，因此先使用匀速运动模型估计当前帧的初始位姿，然后将特征点对应的3D点投影到当前帧，作为该特征点（上一帧的）在当前帧的光流跟踪初始位置，使LK在该位置附近迭代搜索更准确的对应像素，这样可以减少LK光流跟踪的计算量、提高实时性（相比于直接把特征点在上一帧的像素坐标作为当前帧的光流跟踪初始位置而言）。只是它把原本ORBSLAM匀速模型估计位姿改为了变速模型估计位姿。而DF-ORB-SLAM里的光流跟踪就是单纯的2D-2D的光流跟踪，没有利用3D地图点投影来加速光流跟踪。    

需要特别说明的是，论文将上述光流过程称为“反向光流（reverse optical flow）”，但从实际计算方向来看，它仍然是在完成上一帧 \(\rightarrow\) 当前帧的特征点跟踪，并不是通常意义上的当前帧 \(\rightarrow\) 上一帧反向光流；它之所以叫“反向光流”，是因为它采用的是“逆向组合光流（inverse compositional optical flow）”这种优化方法。普通做法是固定上一帧模板，让当前帧不断移动去对齐，这种正向光流的好处是直观、更新简单，对变换是否可逆要求不高，适用范围也更广；但缺点是每次迭代都要重新计算当前帧图像的梯度，Hessian 矩阵也不能复用，所以计算量比较大。逆向组合光流则反过来：先让上一帧模板做一个小位移，用上一帧的梯度来迭代，求出这个小位移后，再把它取逆组合到当前的对齐参数上。它的优点是模板梯度固定、Hessian 可以预先计算并重复使用，每次迭代主要只是采样当前帧和计算残差，因此速度更快，更适合实时SLAM；缺点是要求变换可逆，推导和实现也相对复杂，同时作为局部迭代优化方法，对初始位置仍然比较敏感。论文中的光流只针对特征点邻域 \(8\times8\) 图像块进行局部平移估计，这种变换形式简单，并且可直接进行逆向组合；同时，论文又利用可变速度模型先为光流提供较准确的初始像素位移，以减弱局部优化对初值的敏感性。所以，论文采用这种逆向组合形式，一方面能够利用固定模板带来的较低迭代计算开销，另一方面其局部平移模型和可变速度模型提供的良好初值也较适合这种优化方式。不过需要说明的是，论文正文并未明确说明为了计算效率而选择逆向组合光，因此这一点属于结合其算法形式及逆向组合LK的一般特点作出的推测。 
 
 
### Why does Deep Learning Improve Visual SLAM?里的ORB-SLAM3-OF（论文+代码）
苏黎世大学rpg组2026工作 Why does Deep Learning Improve Visual SLAM?里的ORB-SLAM3-OF里也用的这一思想，当然这里用的基于深度学习的稠密光流。对应代码可见 https://github.com/uzh-rpg/why_does_deep_learning_improve_visual_slam      

ORB-SLAM3-OF中，学习型光流的作用与DF-ORB-SLAM中LK光流的位置预测作用是相似的：都利用光流将上一帧特征的位置直接预测到当前帧的对应区域，然后仅在预测位置附近进行局部搜索。ORB-SLAM3-OF当前实现使用半径3像素的局部窗口，从当前帧已提取的ORB特征点中寻找距离预测位置最近的关特征点，并在2像素距离阈值内接受该匹配；不同于DF-ORB-SLAM，ORB-SLAM3-OF不再通过ORB描述子距离确认匹配，而是直接依赖学习型光流预测和空间位置完成2D数据关联。  

本来我这篇整理文章是讲添加传统光流的，但是由于ORB-SLAM3-OF里学习型光流的作用和DF-ORB-SLAM中LK光流的作用确实比较相似，所以这里简单提一下。   


## ORB-SLAM3AB（论文）  
ORB-SLAM3AB：通过光流帧间匹配增强 ORB-SLAM3 以应对颠簸场景  
文章：ORB-SLAM3AB: Augmenting ORB-SLAM3 to Counteract Bumps with Optical Flow Inter-frame Matching  
下载地址：https://arxiv.org/abs/2411.18174  
这篇论文没有正式发表的期刊，整体我感觉很多细节没有讲清楚，有点混乱，有些点比较有疑问或者说不对，可能是一个完成度不高的作品，而且也没有代码可以参考验证，我暂且把它认为是一个特征点匹配+光流跟踪同时进行的方法吧。          
作者：Yangrui Dong，Weisheng Gong，Qingyong Li，Kaijie Su，Chen He，Z. Jane Wang  
2024年，西北大学(中国)      
论文摘要：
This paper proposes an enhancement to the ORB-SLAM3 algorithm, tailored for applications on rugged road surfaces. Our improved algorithm adeptly combines feature point matching with optical flow methods, capitalizing on the high robustness of optical flow in complex terrains and the high precision of feature points on smooth surfaces. By refining the inter-frame matching logic of ORB-SLAM3, we have addressed the issue of frame matching loss on uneven roads. To prevent a decrease in accuracy, an adaptive matching mechanism has been incorporated, which increases the reliance on optical flow points during periods of high vibration, thereby effectively maintaining SLAM precision. Furthermore, due to the scarcity of multi-sensor datasets suitable for environments with bumpy roads or speed bumps, we have collected LiDAR and camera data from such settings. Our enhanced algorithm, ORB-SLAM3AB, was then benchmarked against several advanced open-source SLAM algorithms that rely solely on laser or visual data. Through the analysis of Absolute Trajectory Error (ATE) and Relative Pose Error (RPE) metrics, our results demonstrate that ORB-SLAM3AB achieves superior robustness and accuracy on rugged road surfaces.  

摘要翻译：  
本文针对崎岖路面环境下的应用，对 ORB-SLAM3 算法进行了改进。改进后的算法巧妙地将特征点匹配与光流方法相结合，充分利用了光流方法在复杂地形中的高鲁棒性以及特征点方法在平滑路面上的高精度。   

通过改进 ORB-SLAM3 的帧间匹配逻辑，我们解决了在不平整路面上出现的帧匹配丢失问题。为避免精度下降，算法进一步引入了自适应匹配机制：在高振动期间，提高对光流点的依赖程度，从而有效保持 SLAM 的定位精度。  

此外，由于适用于颠簸路面或减速带环境的多传感器数据集较为稀缺，我们采集了这类环境下的 LiDAR 和相机数据。随后，我们将改进后的算法 ORB-SLAM3AB 与若干先进的开源 SLAM 算法进行了基准测试，这些算法仅依赖激光数据或视觉数据。  

通过分析绝对轨迹误差（Absolute Trajectory Error，ATE）和相对位姿误差（Relative Pose Error，RPE）等指标，实验结果表明，ORB-SLAM3AB 在崎岖路面环境下表现出了更好的鲁棒性和精度。  


文中还提到ORB-SLAM2S:  
与本文最接近的工作是 ORB-SLAM2S：A Fast ORB-SLAM2 System with Sparse Optical Flow Tracking [31]，该工作由 Y. Diao、R. Cen 和 F. Xue 于 2021 年提出。然而，他们的方法主要利用光流来提高运行速度，而并未针对颠簸场景提升 SLAM 的精度。此外，他们对非关键帧使用光流，对关键帧使用特征点方法，这一设计与本文所提出的集成式方法存在显著区别。
  
论文中具体说到：    
由于复杂性，特征点在帧间匹配过程中容易丢失，而光流方法在帧间匹配中较少丢失轨迹，因为它们仅依赖于光度变化，但光流方法的精度通常较低。因此，将两者有机结合使得在颠簸场景中实现高精度的单目相机SLAM成为可能。ORB-SLAM3AB的处理流程首先是对单目针孔图像进行处理，将其转换为灰度图像，并应用高斯去噪。然后，ORB算法提取特征点，并用于基于光流的帧间匹配。为了增强鲁棒性，我们动态监控每帧之间匹配的特征点数量；如果匹配数过低，我们会稍微增加光流方法选择的点数，以确保即使在颠簸时也能执行帧间匹配。当匹配数足够时，我们会减少光流方法选择的点数，从而提高SLAM的精度。需要注意的是，在ORB-SLAM3中，单纯通过增加特征点数量而非光流点数，可能会导致帧间匹配失败或由于点数过多而显著降低SLAM精度。此外，目前还很少有类似的单目SLAM系统可供对比参考。  

这是论文里画的他们的框架图，对于他们特征点匹配采用DBoW2我表示不解，帧间的匹配正常要么就是投影匹配了，参考关键帧跟踪才会用到基于词袋的匹配，难道作者是把帧间匹配都改为了基于词袋的匹配？但是论文里没有说这个，所以我感觉这篇论文完成度不高，读起来有些点比较模糊不能很好确定。    
![输入图片说明](picture/202609170827.png)

其他介绍文章（其实就是翻译）：https://mp.weixin.qq.com/s/nJEeM7paKL1wBTCrHPd81w    


## A-ORB-SLAM2（代码）
https://github.com/linyicheng1/A-ORB-SLAM2  
2022年  
70个star  
作者linyicheng1是华科的  
A-ORB-SLAM: ORB-SLAM2 + 光流法，得到更加鲁棒且精确的结果   

仓库readme说对应 FKM-EVA: An Image Matching Evaluation based on Data Association Types in vSLAM 这篇论文，但实际这篇论文检索不到。  

https://www.bilibili.com/video/BV1Re4y1m77w/  
![输入图片说明](picture/202609172134.png)
A-ORB-SLAM2的readme里面说它把ORBSLAM2的帧间的投影匹配和局部地图跟踪里的投影匹配都改为了光流跟踪。  

✅ Modify front-end matching method to optical flow method

✅ Modify local map matching method to optical flow method  

这个我自己也亲自部署跑过，感觉还是有些问题，不是那么完善，但还是看下它是如何改动的，学习一下。  

A-ORB-SLAM2 确实实现了两套 SearchByProjectionWithOF()，但目前主流程里只有帧间跟踪的那套真正启用；局部地图的光流匹配函数写了，但 TrackLocalMap() 把它注释掉并直接 return true 了。   
 
A-ORB-SLAM2 当前代码真正启用的是普通帧/关键帧候选帧都先通过光流做帧间跟踪；需要时当前帧再升级成关键帧。对所有帧而言当前没有真正执行局部地图跟踪，因为 TrackLocalMap() 中的 SearchLocalPoints() 被注释掉，并且直接 return true。  

A-ORB-SLAM2 的帧间光流跟踪首先利用匀速运动模型预测当前帧初始位姿；随后调用SearchByProjectionWithOF()，根据上一帧特征点是否已关联地图点，采用两种不同的光流初始位置：对于已有地图点的特征点，利用其世界坐标和当前帧初始位姿将 3D 点投影到当前帧，并以投影位置作为 LK 光流初始值；对于未关联地图点的特征点，则直接以上一帧像素位置作为当前帧 LK 光流初始值，之后统一执行上一帧 → 当前帧的 LK 光流跟踪，并通过前后向一致性检查和基础矩阵 RANSAC 剔除不可靠匹配。   

 **A-ORB-SLAM2不是在创建关键帧时提取ORB特征点，而是只有当当前已经跟踪到的特征数量少于 1500 时，它才额外运行 ORB 提取器。并且它会在已有光流特征周围画 15 px 的 mask，避免重复提取。这个有模仿vinsfusion前端的味道，vinsfusion如果光流跟踪的点数少于MAX_CNT（默认150，可以在配置文件修改），就会cv::goodFeaturesToTrack()补充新特征点，vinsfusion在调用 cv::goodFeaturesToTrack()补充新特征点之前，会先通过 setMask() 构造一个 mask，把已有的、经过光流跟踪保留下来的特征点周围区域屏蔽掉，因此新检测出来的 Shi-Tomasi 角点不会靠已有特征点太近。只是vinsfusion在补充新特征点时不会计算描述子，而A-ORB-SLAM2补充新特征点时会计算描述子。**        

光流跟踪继承来的特征点的描述子是来自于所跟踪的特征点最开始提取的时候计算的描述子。对于没有对应 MapPoint 的光流特征，descriptor 会沿 feature_pt::des_ 从最初一次 ORB 提取一直继承；对于已经关联 MapPoint 的特征，A-ORB-SLAM2 会优先使用该 MapPoint 的 descriptor。   

A-ORB-SLAM2还把原本参考关键帧跟踪的基于词袋的匹配改为了BF暴力描述子匹配 + GMS空间一致性筛选。注意readme里面写有一句 ✅ Modify initialized match to gms match ，这个是指SLAM 单目初始化阶段的初始帧—当前帧匹配，其实现为 ORB descriptor 的 基于 Hamming 距离的暴力匹配（BF） + GMS 空间一致性筛选（原始的ORBSLAM2的单目初始化时的匹配不是暴力匹配，是局部窗口内的ORB描述子匹配 + Hamming距离和方向一致性筛选）；在正常跟踪的参考关键帧跟踪阶段，A-ORB-SLAM2 又单独将原本的 SearchByBoW() 替换成了 SearchWithGMS()，同样采用基于 Hamming 距离的暴力匹配（BF） + GMS。所以 A-ORB-SLAM2 是把单目初始化和参考关键帧跟踪两个阶段改为了基于 ORB 描述子的 BF 暴力匹配与 GMS 空间一致性筛选。看来A-ORB-SLAM2为了让跑的效果不容易跟丢，不惜上暴力匹配，这样去和ORBSLAM2比对可能对ORBSLAM2略为不公，但是暴力匹配可能也是一个减少跟丢情况的方法。             

A-ORB-SLAM2 中局部地图跟踪中没有启用的 SearchByProjectionWithOF() 它的目的是让当前帧和更多地图点确定联系，本质就是通过和多个局部关键帧做光流跟踪使得当前帧和更多地图点产生关联，这样应该便于优化位姿，单看 SearchByProjectionWithOF() 这个函数本身，一次只处理一个关键帧，但在完整的局部地图跟踪流程中，会对多个局部关键帧分别调用这个函数（说明一点，局部关键帧本身就是ORBSLAM里的概念，ORBSLAM里的局部地图跟踪就是当前帧和局部关键帧对应的局部地图点做投影匹配，得到更多匹配关系，但是原始ORBSLAM的局部地图跟踪并不增加当前帧的特征点，而A-ORB-SLAM2中局部地图跟踪的这个SearchByProjectionWithOF()是会增加当前帧的光流跟踪点数的）。SearchByProjectionWithOF()函数具体过程可以概括为：它并不是只有当前帧做光流，而是以局部关键帧 KeyFrame 作为参考图像、当前帧 CurrentFrame 作为目标图像执行两帧 LK 光流；函数先遍历关键帧中已有的 MapPoint，对每个 MapPoint 利用当前帧已有的初始位姿 Tcw 将其 3D 坐标投影到当前图像，得到一个预测位置 (u,v)，该投影结果主要有两个作用：① 判断 MapPoint 在当前相机视野内是否可见，剔除位于相机后方或投影到图像范围之外的点；② 将预测位置 (u,v) 作为 KeyFrame → CurrentFrame 的 LK 光流跟踪初始位置 ，使 LK 在该位置附近迭代搜索更准确的对应像素（注意光流跟踪也是需要有初始值的）。同时取得该 MapPoint 在 KeyFrame 中对应的原始像素 p_kf，然后调用 fbKltTracking(LastFrame->pyr_, CurrentFrame.pyr_, ..., p_kf, p_pred)，即以 KeyFrame 中的 p_kf 为光流起点、以 3D 投影得到的 p_pred 作为当前帧中的 LK 初始估计，在KeyFrame → CurrentFrame两幅图像之间进行 LK 跟踪；通过 LK 前向跟踪、反向跟踪的 forward-backward 误差检查以及基础矩阵RANSAC后，把 LK 得到的当前帧像素位置写入 CurrentFrame 的 mvKeys，并把关键帧中原来的那个 MapPoint 指针直接绑定到这个像素位置，从而建立 MapPoint ↔ CurrentFrame 2D point 对应关系；因此这里没有传统 ORB-SLAM2 的投影后在当前帧附近搜索 ORB 特征，再比较描述子的步骤，当前帧中的对应位置本质上是 LK 计算出来的像素位置，而不是必须先由 ORB 检测出来的特征点。这个局部地图跟踪的 SearchByProjectionWithOF() 函数虽然没有启用，但是它的思想我觉得可以参考学习，作者还是花了一番心思的。    
A-ORB-SLAM2帧间跟踪和局部地图跟踪中的两个SearchByProjectionWithOF()中的把3D地图点的投影点作为光流跟踪的初始位置的这种操作，在OV²SLAM和ORB-SLAM3-LK-Repeatability也有使用，OV²SLAM中的帧间光流跟踪，也是对于已经和3D地图点绑定的特征点，由于已知特征点对应的3D点在世界坐标系下的坐标，因此先使用匀速运动模型估计当前帧的初始位姿，然后将特征点对应的3D点投影到当前帧，作为该特征点（上一帧的）在当前帧的光流跟踪初始位置，使LK在该位置附近迭代搜索更准确的对应像素，这样可以减少LK光流跟踪的计算量、提高实时性。因为LK将光度误差最小化写成一个关于特征点位置的非线性最小二乘问题，并通过局部一阶线性化迭代求解，因此，它属于局部迭代优化，初始位置决定了线性化所处的位置，并直接影响收敛速度、收敛范围以及最终能否找到正确匹配。其中OV²SLAM是2021年的作品，比A-ORB-SLAM2早。  

需要注意的一点，A-ORB-SLAM2 中局部地图跟踪里的SearchByProjectionWithOF函数在进行光流跟踪的时候没有考虑到和当前帧已有的跟踪点重复的问题，像原始的ORBSLAM在局部地图跟踪时候的投影匹配时，会剔除掉当前帧在前面帧间投影匹配时已经匹配的特征点。可能作者对这个局部地图跟踪里的SearchByProjectionWithOF函数还没有真正完全写好，所以这可能也是为什么实际并没有运行这个函数而是注释掉了。  

而当前仓库实际运行的局部地图跟踪实际的流程是：Tracking::TrackLocalMap() 当前代码首先只调用 UpdateLocalMap()，随后就直接 return true， SearchLocalPoints() 被注释掉了，后面的 PoseOptimization()、mnMatchesInliers 统计以及局部地图跟踪成功性判断也全部因为这个提前返回而不会执行；而 UpdateLocalMap() 做的只是更新局部关键帧和局部 MapPoint 集合，其中 UpdateLocalKeyFrames() 根据当前帧已经存在的 MapPoint 观测关系选择局部关键帧，UpdateLocalPoints() 再收集这些局部关键帧看到的 MapPoint，并没有把这些 MapPoint 与当前帧重新匹配。  
所以当前代码实际是：上一阶段 TrackWithMotionModel() 已经通过LastFrame → CurrentFrame的 SearchByProjectionWithOF(Frame&, const Frame&) 完成帧间光流跟踪，并用这些对应关系进行 PoseOptimization()（原始的ORBSLAM2在帧间匹配完后也会进行一次PoseOptimization()）；随后进入 TrackLocalMap() 时，只更新 local map 数据结构，不再执行Local KeyFrame → CurrentFrame的局部地图光流匹配。  


```
当前代码实际运行流程：
上一帧──光流──>当前帧
               ↓
         Pose Optimization
               ↓
         TrackLocalMap()
               ↓
        UpdateLocalMap()
               ↓
   只更新 Local KF / Local MP
               ↓
          return true
               ↓
        NeedNewKeyFrame()
```

上面流程里说到帧间匹配完后的位姿优化PoseOptimization()，使用的是 g2o 做的单帧位姿非线性优化（Motion-Only BA）：MapPoint 的 3D 坐标固定，只优化当前帧的 6-DoF 相机位姿 Tcw。在 TrackWithMotionModel() 中，前面的 SearchByProjectionWithOF() 先得到 CurrentFrame.mvpMapPoints[i] 与当前帧像素 CurrentFrame.mvKeysUn[i] 的对应关系，然后把当前由运动模型得到的 mCurrentFrame.mTcw 作为优化初值；Optimizer::PoseOptimization() 为当前帧建立一个 g2o::VertexSE3Expmap 位姿节点，再为每一个 MapPoint ↔ 当前帧像素 建立投影误差边 EdgeSE3ProjectXYZOnlyPose（单目）或 EdgeStereoSE3ProjectXYZOnlyPose（双目），其中 MapPoint 的世界坐标 Xw 是固定的，观测则是当前帧实际的 (u,v)（双目还包括右目坐标），优化目标就是不断调整 Tcw，使 3D MapPoint 按新的 Tcw 投影后的像素位置尽可能接近这些实际观测像素。代码使用 Levenberg-Marquardt 求解器，并加入 Huber Robust Kernel；随后进行 4 轮、每轮 10 次迭代的优化，根据重投影误差的 chi² 阈值把对应关系判为内点/外点，外点在下一轮中降低到 level 1、暂不参与优化，最后把优化后的 Tcw 写回 CurrentFrame。  


我再把 A-ORB-SLAM2 和 orbslam2-with-LK-optical-flow 做个简单的对比。  
因为A-ORB-SLAM2通过光流跟踪的方式传递了描述子，这样保证光流跟踪的每帧的特征点都是带有描述子的，而且当已经跟踪到的特征数量 少于 1500 时，它还会额外运行 ORB 提取器。这样保证了它任何一帧都可以选为关键帧，不用提前准备什么，它没有改动原本ORBSLAM2创建关键帧的位置或者说时候。  
而orbslam2-with-LK-optical-flow是把新增特征点和创建关键帧绑定到一起了，它改动的原本ORBSLAM2创建关键帧的位置或者说时候。  
    
对于orbslam2-with-LK-optical-flow，创建关键帧时，是对整幅图像重新提取ORB特征点并计算描述子，光流跟踪跟踪到的点是不再考虑直接抛弃了的，下一帧来时进行光流跟踪是基于这些新提取的ORB特征点进行的光流跟踪，这个和A-ORB-SLAM2是不同的，A-ORB-SLAM2是当当前已经跟踪到的特征数量少于 1500 时，它会额外运行 ORB 提取器。并且它会在已有光流特征周围画 15 px 的 mask，避免重复提取，光流跟踪的点的描述子继承自之前跟踪的点。这里的区别决定了两者不同的处理方式。对于创建关键帧，我还想顺带说说OV²SLAM，OV²SLAM它的每帧都是连续进行光流跟踪的，当光流跟踪的点越来越少，要补充新的特征点时，都是统一通过创建关键帧来提取新特征点进行补充，而且关键帧中的特征点及其描述子 = 当前帧经过 KLT 跟踪后的点 + 为这些点计算描述子 + 在空区域检测新的点并计算描述子，和A-ORB-SLAM2以及orbslam2-with-LK-optical-flow又略微有所不同。      

仔细体会下它们的区别。  
A-ORB-SLAM2可能是真的想做纯的光流跟踪。 

## ORB-SLAM2S（论文）   
论文：ORB-SLAM2S: A Fast ORB-SLAM2 System with Sparse Optical Flow Tracking  
2021年，重庆大学自动化学院    
类型：非关键帧用光流，关键帧提取特征点并计算描述子。      
论文摘要：  
This paper presents ORB-SLAM2S, a fast and complete simultaneous localization and mapping (SLAM) system based on ORB-SLAM2 for monocular, stereo, and RGB-D cameras. The system works, ensuring accuracy simultaneously, in real-time on standard central processing units (CPU) at a faster speed in small and large indoor and outdoor environments. The system includes a lightweight front-end which is a sparse optical flow method for non-keyframes to avoid the extraction of keypoints and descriptors that allows for high-speed real-time performance. For keyframes, a feature-based method is used to ensure the accurate trajectory estimation almost the same as ORB-SLAM2. The evaluation of famous public sequences shows that our method achieves almost the same state-of-the-art accuracy as ORB-SLAM2 and faster speed performance which is 3~5 times that of ORB-SLAM2, being in most cases the faster SLAM solution. As proved by experiments, the system provides a fast and lightweight visual SLAM while ensuring accuracy for low-cost mobile devices.  

摘要翻译：  
本文提出了 ORB-SLAM2S，这是一个基于 ORB-SLAM2、适用于单目、双目和 RGB-D 相机的快速且完整的同步定位与建图（SLAM）系统。该系统在保证精度的同时，能够在标准中央处理器（CPU）上，以更快的速度实现实时运行，并适用于大、小规模的室内和室外环境。  

该系统包含一个轻量级前端：对于非关键帧，采用稀疏光流方法，从而避免关键点和描述子的提取，实现高速实时运行。对于关键帧，则采用基于特征的方法，以保证轨迹估计的精度与 ORB-SLAM2 基本相当。  

在公开数据序列上的评估结果表明，我们的方法能够达到与 ORB-SLAM2 几乎相同的当前最先进精度，同时具有更快的运行速度，其速度约为 ORB-SLAM2 的 3～5 倍，在大多数情况下都是速度更快的 SLAM 解决方案。  

实验结果证明，该系统在保证精度的同时，能够为低成本移动设备提供一种快速且轻量级的视觉 SLAM 方案。  



ORB-SLAM2AB的论文里也提到了ORB-SLAM2S，里面是这么说的：与我们工作最密切相关的是 2021 年由 Y. Diao, R. Cen 和 F. Xue 提出的 ORB-SLAM2S [31] : 一种具有稀疏光流 跟踪的快速 ORB-SLAM2 系统。然而，他们的方法专注于 通过光流提高运行速度，而没有增强 SLAM 在颠簸场景 中的准确性。此外，他们对非关键帧使用光流，对关键帧使用特征点方法，这与我们设计的集成方法显著不同。相比之下，我们的算法增强了 SLAM 在颠簸条件下的鲁棒性和精度，并且还与激光 SLAM 在相同的路线进行了比较。 

其他介绍ORB-SLAM2S的文章（其实就是论文翻译）：https://blog.csdn.net/qq_42257666/article/details/129711750   
 
## FastORB-SLAM（论文）  
论文：Fast ORB-SLAM without Keypoint Descriptors  
2021年，湖南大学机器人视觉感知与控制技术国家工程实验室  
下载地址：https://arxiv.org/pdf/2008.09870  
类型：非关键帧用光流，关键帧提取特征点并计算描述子。      
论文摘要:

Indirect methods for visual SLAM are gaining popularity due to their robustness to environmental variations. ORB-SLAM2 [1] is a benchmark method in this domain, however, it consumes significant time for computing descriptors that never get reused unless a frame is selected as a keyframe. To overcome these problems, we present FastORB-SLAM which is light-weight and efficient as it tracks keypoints between adjacent frames without computing descriptors. To achieve this, a two stage descriptor-independent keypoint matching method is proposed based on sparse optical flow. In the first stage, we predict initial keypoint correspondences via a simple but effective motion model and then robustly establish the correspondences via pyramid-based sparse optical flow tracking. In the second stage, we leverage the constraints of the motion smoothness and epipolar geometry to refine the correspondences. In particular, our method computes descriptors only for keyframes. We test FastORB-SLAM on TUM and ICL-NIUM RGB-D datasets and compare its accuracy and efficiency to nine existing RGB-D SLAM methods. Qualitative and quantitative results show that our method achieves state-of-the-art accuracy and is about twice as fast as the ORB-SLAM2.  

摘要翻译： 
由于具有较强的环境变化鲁棒性，基于间接法的视觉 SLAM 正日益受到关注。ORB-SLAM2 [1] 是该领域的一种基准方法，然而，它需要花费大量时间计算描述子，而这些描述子除非对应帧被选为关键帧，否则通常不会被再次使用。为了解决这些问题，我们提出了 FastORB-SLAM。该方法轻量且高效，因为它在相邻帧之间跟踪关键点，而无需计算描述子。  

为实现这一目标，我们提出了一种基于稀疏光流的两阶段、与描述子无关的关键点匹配方法。在第一阶段，我们利用一个简单但有效的运动模型预测初始关键点对应关系，然后通过基于图像金字塔的稀疏光流跟踪，鲁棒地建立关键点对应关系。在第二阶段，我们利用运动平滑性约束和极线几何约束进一步细化这些对应关系。  

特别地，我们的方法仅针对关键帧计算描述子。我们在 TUM 和 ICL-NIUM RGB-D 数据集上对 FastORB-SLAM 进行了测试，并将其精度和效率与九种现有的 RGB-D SLAM 方法进行了比较。定性和定量实验结果表明，我们的方法取得了当前最先进的精度，并且其运行速度约为 ORB-SLAM2 的两倍。  


论文中还说到：  
我们注意到，在间接方法中，关键点描述子的计算非常耗时，而除关键帧之外，这些描述子通常不会再次被使用。这会造成大量计算资源浪费。  
如果能够在相邻帧之间（或者等价地，在 Tracking 线程中）建立可靠的关键点对应关系，而无需提取描述子，那么就能够在不损失精度的情况下显著降低计算成本。  
基于以上考虑，本文提出了 FastORB-SLAM，一种快速、轻量级的视觉 SLAM 系统，能够实时输出高精度的 6-DoF 位姿估计。  

**对比 ORB‑SLAM2（传统间接法）**：FastORB‑SLAM 相邻帧之间依靠灰度匹配而非描述子匹配建立关键点对应，**跟踪阶段不计算关键点描述子，只有被选为关键帧时才计算描述子**；而 ORB‑SLAM2 对每一帧都计算描述子。  

FastORB-SLAM 采用了一种新的系统结构：

* 相邻帧之间通过最小化灰度误差进行关键点匹配（也就是光流）；
* 非相邻帧之间，即关键帧之间，则通过关键点描述子进行匹配。

这种设计在定位精度和计算复杂度之间取得了平衡。  


这篇论文对应的github仓库 https://github.com/cnqiangfu/FastORB-SLAM 实际只有一个readme，没有代码。   

其他介绍FastORB-SLAM的文章：https://mp.weixin.qq.com/s/O1glFNSphYRTRm9J8i6PxA      




## orbslam2-with-LK-optical-flow（代码）  
github地址：https://github.com/gangjiangliu/orbslam2-with-LK-optical-flow   
2019年  
82个star  
类型：非关键帧用光流，关键帧提取特征点并计算描述子。        

无论文，是此csdn博主的一个工程项目：https://blog.csdn.net/suffeeen/article/details/103799978   
orbslam中关键帧只占所有帧中的一部分，提取特征点是orbslam中比较耗时的部分。  
使用光流法跟踪非关键帧，不需要提取所有帧的特征点。  
因为关键帧之间还是使用特征点计算相机位姿，orbslam也只会优化关键帧，这样的修改对精度影响较小，但能提高orbslam运行效率。  
主要工作：  

    在include文件夹内增加LK.h文件，实现cv::Mat computeMtcwUseLK(KeyFrame *lastKeyFrame, Mat color, bool lastColorIsKeyFrame, Mat K, Mat mDistCoef)函数    

    把函数放到tracking.cpp，并修改viewer.cpp一小部分内容，使光流法跟踪特征点可视化    

    在orbslam计算相机位姿前，使用光流法跟踪上一关键帧的特征点，并用pnpransac计算相机位姿。  

    未屏蔽orbslam2自带的特征点法计算非关键帧相机位姿，两种方法同时进行  

本项目已经开源到https://github.com/suffeeen/orbslam2-with-LK-optical-flow/    


在这个仓库中，作者新增的 LK 光流路径只用于 RGB-D。  

同时一些实现细节说明如下：  

① 关键帧会不会做帧间投影匹配？  
会。 正常情况下走 TrackWithMotionModel() → SearchByProjection(mCurrentFrame,mLastFrame,...)；而这里的 mLastFrame 实际上通常是上一个真正进入 Track() 的关键帧。  

② 关键帧在局部地图跟踪里还会不会继续做投影匹配？  
会。 TrackLocalMap() → SearchLocalPoints() → SearchByProjection(mCurrentFrame,mvpLocalMapPoints,...)，这是第二次投影匹配。  

③ 非关键帧在局部地图跟踪里做不做投影匹配？  
不做。 非关键帧根本不调用 Track()，所以不会进入 TrackLocalMap()；它只执行 KLT + PnP-RANSAC，也就是上一帧图像 2D → 当前帧图像 2D 的 KLT 跟踪，然后使用这批 2D 点对应的 3D MapPoint 做 PnP 得到位姿。 

④ 什么时候判断一帧是否是关键帧    
原始的ORBSLAM2是在局部地图跟踪完成之后才判断一帧是否是关键帧，orbslam2-with-LK-optical-flow则是改为了这样，它有两次是否是关键帧的判断，一次是在光流跟踪之前，一次是在光流跟踪完pnp完之后，局部地图跟踪之前。当前帧首先通过 NeedNewKeyFrame() 进行预判；若需要则提取ORB特征点和计算描述子，若无需关键帧，则采用 LK 光流 + PnP 进行快速跟踪，并再次进行关键帧预判（如果第一次已经判定为关键帧这次就不用判断了），如果第二次判定需要关键帧，则它会被作为关键帧，于是提取ORB特征点和计算描述子，进入后续的局部地图跟踪流程，局部地图跟踪之后会调用 CreateNewKeyFrame() 创建关键帧，这时是正式成为关键帧，只要第一次NeedNewKeyFrame()为true以及第二次NeedNewKeyFrame()为true的帧都会被创建为关键帧。 
对于第二次NeedNewKeyFrame()值得说一说，因为它是结合光流的跟踪情况来进行判断是不是要新建关键帧提取特征点计算描述子，这个就考虑到了光流跟踪会越跟越少的情况。LK 光流阶段首先统计当前帧的有效跟踪点数量 mnMatchesInliers，第二次 NeedNewKeyFrame() 通过有效跟踪点绝对数量过少（<300、尤其 <100）以及相对于之前跟踪点数量快速下降超过一半来判断当前 LK 跟踪是否变差，同时结合关键帧间隔等条件；一旦触发，就停止 LK 快速路径，重新构造带 ORB 特征的 Frame，进入 ORB-SLAM2 局部地图跟踪流程，并在跟踪成功后创建关键帧。       
后面两个工程orbslam2-with-KLT 和 LK-ORB-SLAM 的关键帧判断流程与 orbslam2-with-LK-optical-flow 基本是相同的。  
![输入图片说明](picture/202610051759.png)



## orbslam2-with-KLT（代码）  
无论文，github地址：https://github.com/Xiao-Hu-Z/orbslam2-with-KLT  
2020年  
18个star  
类型：非关键帧用光流，关键帧提取特征点并计算描述子。        

从代码上看，orbslam2-with-KLT基本就是orbslam2-with-LK-optical-flow的复制。  
下面是orbslam2-with-KLT的readme里的内容  

1.改进点思路：

orbslam也只会优化关键帧，关键帧只占所有帧中的很小一部分，提取特征点是orbslam中非常耗时的部分。

    在Track前面加金字塔光流，根据光流结果判断是否为关键帧。可以根据光流跟踪到的点数量。若数量太少，就需要加入关键帧

    对于关键帧，提取特征点，然后重新采用特征点法跟踪这些特征点。

    对于非关键帧，不会进入orbslam2的三个线程，阻止了非关键帧提取特征点和后续的计算，只通过3D点到2D平面的投影（PnPRansac）来计算相机位姿。

2.主要工作：

    在include文件夹内增加LK.h文件，实现cv::Mat computeMtcwUseLK(KeyFrame *lastKeyFrame, Mat color, bool lastColorIsKeyFrame, Mat K, Mat mDistCoef)函数
    在orbslam计算相机位姿前，使用光流法跟踪上一关键帧的特征点，并用pnpransac计算相机位姿。


orbslam2-with-KLT和orbslam2-with-LK-optical-flow一样只对RGBD模式添加了光流。    
表面上看一个叫LK一个叫KLT，对应含义如下    
LK（Lucas–Kanade）：核心是通过图像梯度和亮度一致性，迭代求解一个小窗口内的位移。  
KLT（Kanade–Lucas–Tomasi）：在 LK 跟踪基础上，结合 Tomasi 的特征点选择思想，强调选择适合进行跟踪的角点/纹理点。  
实际两个的光流实现完全一样。  

## LK-ORB-SLAM（代码）  
无论文，仅有代码  
https://github.com/lllgogogzh/LK-ORB-SLAM  
2022年  
16个star  
类型：非关键帧用光流，关键帧提取特征点并计算描述子。       

LK-ORB-SLAM是在orbslam2-with-LK-optical-flow代码基础上修改而来的，其关键帧走原始 ORB-SLAM2处理路线(也就是关键依旧做帧间投影匹配(和上一关键帧)和局部地图跟踪)、非关键帧使用 LK 光流 + PnP的架构基本保持不变，在此基础上主要增加了 LK 位姿的 g2o 优化，并调整了 PnP 参数和关键帧生成策略。两者都是改的RGBD模式。      

## 融合LK光流改进的ORB⁃SLAM2算法研究   
融合LK光流改进的ORB-SLAM2算法研究[J].现代电子技术,2025,48(22):8-14,7.  
2025年，贵州大学的，可能是一篇水论文，里面有个别句子都读不通顺...可能都没太认真写。  
简单总结：非关键帧用光流，关键帧提取特征点并计算描述子。        
      
论文思路也是非关键帧用光流跟踪，关键帧还是提取ORB特征点和描述子，也是用的RGBD模式。感觉就是参考的orbslam2-with-LK-optical-flow，orbslam2-with-KLT，LK-ORB-SLAM的这几个工程，正好这几个代码工程没有对应论文，就把这个论文当做对这几个工程的一个简单整理吧，整体可读性不高。      
![输入图片说明](picture/202609210847.png)  

1.1.4 跟踪线程的关键帧选择策略 一节说到  
本文所提出的算法在跟踪线程的光流跟踪模块时，一旦跟踪的地图点数量较少，就会将该帧图像认定为关键帧。启用基于特征点法的跟踪模块，并且将阈值设定为 200，这样系统就能良好运行。  
这个也和orbslam2-with-LK-optical-flow，orbslam2-with-KLT，LK-ORB-SLAM的这几个工程的思路大体相似（不能说完全一模一样，因为代码的判断逻辑会比这更多更复杂）。      

## 一种基于LK光流法与ORB-SLAM2的导航定位方法（专利）  
2021年，北京工业大学  
类型：非关键帧用光流，关键帧提取特征点并计算描述子。        

专利摘要：  
本发明公开了一种基于LK光流法与ORB-SLAM2的导航定位方法，该方法在ORB-SLAM2的基础上加入基于GPU的光流算法，根据光流追踪特征点的数量，作为当前帧是否为关键帧的判断条件，并且对于非关键帧，不会进入ORB-SLAM2的三个线程，阻止了非关键帧提取特征点和后端的计算，从而加快ORB-SLAM2对Tracking线程处理，增强了算法的实时性，而且并不影响其鲁棒性，适用于汽车的自动驾驶和AGV物流小车的定位与导航。   
下图是专利的配图   
![输入图片说明](picture/202610041536.png)


## OV²SLAM（论文+代码） 
OV2SLAM : A Fully Online and Versatile Visual SLAM for Real-Time Applications   
2021年，法国国立航空航天研究局    
https://github.com/ov2slam/ov2slam  
688个star  
这是目前唯一一个论文+代码都有的    
类型：非关键帧帧用光流，关键帧帧提取特征点并计算描述子。  

这个我自己也亲自部署跑过。    

论文摘要：  
Many applications of Visual SLAM, such as augmented reality, virtual reality, robotics or autonomous driving, require versatile, robust and precise solutions, most often with real-time capability. In this work, we describe OV²SLAM, a fully online algorithm, handling both monocular and stereo camera setups, various map scales and frame-rates ranging from a few Hertz up to several hundreds. It combines numerous recent contributions in visual localization within an efficient multi-threaded architecture. Extensive comparisons with competing algorithms shows the state-of-the-art accuracy and real-time performance of the resulting algorithm. For the benefit of the community, we release the source code:
https://github.com/ov2slam/ov2slam  

摘要翻译：  
视觉 SLAM 的许多应用，例如增强现实、虚拟现实、机器人以及自动驾驶，都要求具有通用性、鲁棒性和高精度的解决方案，而且通常还需要具备实时运行能力。

在本文中，我们介绍了 OV²SLAM，这是一种完全在线（fully online）的视觉 SLAM 算法，能够处理单目和双目相机配置，适用于不同的地图尺度以及从几赫兹到数百赫兹不等的帧率。

该方法将近年来视觉定位领域的多项最新研究成果融合到一个高效的多线程架构中。通过与其他具有竞争力的算法进行广泛比较，结果表明，所提出算法具有当前最先进的精度和实时性能。

为了便于社区使用，我们公开了源代码：
https://github.com/ov2slam/ov2slam  

我需要先说明一点，和前面介绍的orbslam2-with-LK-optical-flow不同，OV²SLAM不是简单在ORBSLAM2上改动，而是在系统结构和后端优化方面继承了ORBSLAM2的关键帧、地图点、共视图、局部地图、局部BA和回环等经典设计，对其前端跟踪、地图构建、局部地图关联等进行了大幅重构。但是它融合光流的思想我们是可以借鉴然后去修改ORBSLAM的。     

论文中有说：  

在OV²SLAM中，我们将特征提取限制在关键帧上，后续帧通过最小化光度误差跟踪特征，从而大幅降低计算量。与纯直接法不同的是，我们仍像ORB-SLAM一样，利用提取的描述子进行局部地图跟踪，但仅在关键帧上执行该步骤。   
关键帧创建时用 grid 策略选 Shi-Tomasi 响应最高的点，并给所有跟踪得到的或新检测的 keypoint 算 BRIEF 描述子。    

![输入图片说明](picture/202609210946.png)  

这是 https://zhuanlan.zhihu.com/p/422444946 中总结的流程图  
可以看到，OV²SLAM 对输入帧首先进行 KLT 光流跟踪，并利用跟踪得到的 2D–3D 对应关系进行当前帧位姿估计；随后根据跟踪质量、视差以及与上一关键帧的关系判断当前帧是否需要创建关键帧。只有被选为关键帧的帧，才进一步进行特征点补充检测，并为已有跟踪点和新检测点计算 BRIEF 描述子。所以关键帧中的特征点及其描述子 = 当前帧经过 KLT 跟踪后的点 + 为这些点计算描述子 + 在空区域检测新的点并计算描述子。也就是OV²SLAM它的每帧都是连续进行光流跟踪的，当光流跟踪的点越来越少，要补充新的特征点时，都是统一通过创建关键帧来提取新特征点进行补充，不是每当光流点数下降就立即在当前帧补点并再次进行光流。      
这里面还值得一说的就是光流跟踪时对于2D关键点（就是特征点还没有和3D地图点绑定）和3D关键点（即已完成三角化的点，也就是特征点和某个3D地图点绑定了）的不同处理方式。   
 **对于已经和3D地图点绑定的特征点，由于已知特征点对应的3D点在世界坐标系下的坐标，因此先使用匀速运动模型估计当前帧的初始位姿，然后将特征点对应的3D点投影到当前帧，作为该特征点（上一帧的）在当前帧的光流跟踪初始位置，使LK在该位置附近迭代搜索更准确的对应像素（注意光流跟踪也是需要有初始值的），这样可以减少LK光流跟踪的计算量、提高实时性。因为LK将光度误差最小化写成一个关于特征点位置的非线性最小二乘问题，并通过局部一阶线性化迭代求解，因此，它属于局部迭代优化，初始位置决定了线性化所处的位置，并直接影响收敛速度、收敛范围以及最终能否找到正确匹配。ORB-SLAM3-LK-Repeatability和A-ORB-SLAM2里也有这种操作，其中A-ORB-SLAM2和OV²SLAM一样帧间光流跟踪时把上一帧的特征点分为两种情况处理，ORB-SLAM3-LK-Repeatability则是帧间光流跟踪时只处理和地图点关联的特征点。**              
对于没有和3D地图点绑定的特征点，就把它在上一帧的像素坐标作为当前帧光流跟踪的初始位置。    
![输入图片说明](picture/202610051135.png)


在局部地图跟踪部分：  
在输出实时pose的时候，ORBSLAM2精度比OV²SLAM高，相比于ORBSLAM2使用TrackLocalMap来进行motion-only的BA而言，OV²SLAM输出的实时pose是通过PnP计算出来的。虽然OV²SLAM也有TrackLocalMap,但是他这一步仅进行特征点的re-track, 没有进行位姿计算。（ https://mp.weixin.qq.com/s/5lUgi-KgLDddaDeIVpT9sA ）  


在Local Bundle Adjustment部分  
局部BA通过对局部地图执行多视图优化，降低视觉测量噪声带来的漂移。经典做法是仅优化最近若干关键帧的位姿。与之不同，我们参考ORB-SLAM的思路，利用共视图，将与最新关键帧$K_i$至少共享25个共同观测点的所有关键帧都纳入优化。同时，这些关键帧观测到的所有3D地图点也全部纳入BA。


介绍OV²SLAM的文章：
https://zhuanlan.zhihu.com/p/422444946（推荐）    
https://zhuanlan.zhihu.com/p/707940892   里面说：ov2slam作为近年来继ORB-SLAM2之后最为经典的基于多视图几何的SLAM方法, 在定位和建图的精度和鲁棒性上都有很大提高, 因此在也在很多最新的文章中作为Baseline, 因此, 学习ov2slam的源码是非常有必要的.（我个人并不认同这种说法）    
https://blog.csdn.net/lovely_yoshino/article/details/128472331      

## LK-ORB-SLAM2（论文）  
Fast stereo visual odometry based on LK optical flow and ORB-SLAM2  
作者：Chuanye Tang, Xinwen Zhao, Jianfeng Chen, Long Chen, Yazhou Zhou  
江苏大学汽车工程研究院  
期刊：Multimedia Systems, 2022, 28(6): 2005–2014  
DOI：10.1007/s00530-020-00662-9。论文在线发表时间为 2020 年 6 月 11 日，正式期刊卷期为 2022 年。 
有github地址 https://github.com/ZhaoXinwen19940715/LK-ORB-SLAM2 ，但里面没有代码，只有实验结果，从时间以及作者上(仓库所有者ZhaoXinwen也是此论文作者之一)可以对应上确定是和此论文对应的LK-ORB-SLAM2。   
类型：非匹配帧用光流，匹配帧提取特征点并计算描述子。        

论文摘要：  
A stereo visual odometry algorithm based on the fusion of optical flow tracking and feature matching called LK-ORB-SLAM2 was proposed. In LK-ORB-SLAM2, the operation of optical flow tracking is introduced to adjust the intensive and time-consuming operation of feature matching. This requires solving a key issue: how to solve the problem of losing feature points during optical flow tracking. For this reason, an adaptive matching-frame insertion scheme is proposed to stop optical flow tracking in time and inserts matching-frames and detect new feature points at the right time to keep LK-ORB-SLAM2 running. The experiment on the KITTI and EuRoC data set showed that LK-ORB-SLAM2 reduced the average processing time per frame of ORB-SLAM2 by about 70%, with the change of less than 2% in its accuracy.  

摘要翻译：  
本文提出了一种基于光流跟踪与特征匹配融合的双目视觉里程计（Visual Odometry，VO）算法，称为 LK-ORB-SLAM2。  

在 LK-ORB-SLAM2 中，引入了光流跟踪操作，以减轻特征匹配这一计算量大且耗时的操作所带来的负担。这就需要解决一个关键问题：如何解决光流跟踪过程中出现的特征点丢失问题。  

为此，本文提出了一种自适应匹配帧插入方案（adaptive matching-frame insertion scheme），在适当的时机及时停止光流跟踪，插入匹配帧，并检测新的特征点，从而使 LK-ORB-SLAM2 能够持续运行。  

在 KITTI 和 EuRoC 数据集上的实验表明，与 ORB-SLAM2 相比，LK-ORB-SLAM2 将每帧平均处理时间降低了约 70%，同时其精度变化小于 2%。  

LK-ORB-SLAM2论文中所给的流程图    
![输入图片说明](picture/202609171607.png)  

这里对LK-ORB-SLAM2做下详细说明，LK-ORB-SLAM2 将连续图像帧分为匹配帧和跟踪帧：首先把第一帧设为匹配帧，进行特征提取和特征匹配；随后连续若干帧作为跟踪帧，只利用 LK 光流跟踪已有特征点，而不重新进行特征匹配。经过这一段光流跟踪后，在下一帧设置一个新的匹配帧，重新提取特征并进行匹配；之后再根据上一段光流跟踪过程中特征点的丢失比例判断光流跟踪难度，特征点丢失越多，说明跟踪越困难，下一次就越早插入匹配帧；特征点丢失越少，则可以继续进行更多帧的光流跟踪。因此，其基本规则就是：匹配帧负责重新建立特征，匹配帧之间的若干帧负责用 LK 光流跟踪，而下一次匹配帧的位置根据上一段光流跟踪的特征点丢失情况自适应确定。  
ORB负责周期性的特征重新建立和特征匹配；LK光流负责两个匹配帧(matching-frame)之间的光流跟踪帧(tracking-frames)的帧间特征跟踪。所以它的光流和ORB是交替进行的，只是以前的一般是关键帧用ORB，非关键帧是用光流，它这里是匹配帧(matching-frame)用ORB，非匹配帧也就是光流跟踪帧(tracking-frames)用光流。   

我说下我个人的理解，我感觉它这里就是把关键帧和非关键帧换了个说法变为匹配帧和非匹配帧，因为可以看到前面大部分给ORBSLAM加入光流的工作，就是把普通帧改为光流跟踪，关键帧还是继续ORB特征点提取和描述子计算，普通帧改为光流跟踪后后面的局部地图跟踪也就跳过了，普通帧的位姿通过pnp得到，关键帧的帧间的投影匹配也是和上一关键帧进行了，不是上一帧，也就是关键帧和关键帧之间做投影匹配，你把它叫做匹配帧那也没有问题啊，我感觉实质都一样，只是这篇论文没有具体说跟踪线程送入到局部建图线程的是哪些帧，所以它也没有说谁是关键帧罢了，鉴于论文没有具体讨论谁是关键帧，以及后续如何处理的，也没有对应代码，我也不能说百分之百是这样，仅作为我个人解读，帮助大家理解。   

## LK-ORB-SLAM3（论文）  
LK-ORB-SLAM3: An RGB-D Visual SLAM Algorithm Fusing Optical Flow Tracking and Feature Matching  
作者： Juan Dai, Shengqiang Sun, Jingwei Liu, Zhong Su  
北京信息科技大学  
会议： 2024 7th International Conference on Robotics, Control and Automation Engineering (RCAE 2024)  
类型：非匹配帧用光流，匹配帧提取特征点并计算描述子。        

论文摘要： 
In response to the issue of poor real-time performance caused by the large computational load of feature-based methods, this paper proposed an RGB-D visual SLAM algorithm which integrates optical flow and feature-based methods. This algorithm combined optical flow with the feature-based method, effectively improving the real-time performance of the algorithm while maintaining high precision. Firstly, keyframes are matched using feature-based methods, and camera motion is computed by minimizing the reprojection error. For non-keyframes, keypoints are extracted without computing descriptors and tracked using the optical flow pyramid, and pose estimation is achieved by minimizing the photometric error. Secondly, a dual mechanism based on time and space is employed to execute keyframes insertion which ensures tracking stability. Additionally, an adaptive threshold algorithm is proposed to enhance tracking robustness in low-light environments. Experimental results on the TUM dataset indicated that, with comparable average localization accuracy, the proposed algorithm reduces average tracking cost by 37.19%, achieving real-time frame rates of up to 45 fps on mid-to-low-performance CPUs.  

摘要翻译：  
针对基于特征的方法由于计算负载较大而导致实时性能较差的问题，本文提出了一种融合光流方法与基于特征的方法的 RGB-D 视觉 SLAM 算法。该算法将光流与基于特征的方法相结合，在保持较高精度的同时，有效提升了算法的实时性能。  

首先，对于关键帧，采用基于特征的方法进行匹配，并通过最小化重投影误差计算相机运动。对于非关键帧，在不计算描述子的情况下提取关键点，并利用光流金字塔对其进行跟踪，同时通过最小化光度误差实现位姿估计。   

其次，采用一种基于时间和空间的双重机制执行关键帧插入，以保证跟踪的稳定性。此外，本文还提出了一种自适应阈值算法，用于增强算法在低光照环境下的跟踪鲁棒性。  

在 TUM 数据集上的实验结果表明，在平均定位精度相当的情况下，所提出的算法将平均跟踪计算开销降低了 37.19%，并且在中低性能 CPU 上实现了最高 45 fps 的实时处理帧率。  





---

以上就是这十几项工作的全部介绍了，整个看下来相信会对ORBSLAM2/3中加入LK光流跟踪有一个总体的认识，并形成一些基本思路，具体使用用哪种方式，还需要结合自己实际的场景进行测试评估，找到效果合适的方法。      

> 部分内容是个人解读，仅供参考  
  


---

刚刚又发现一个 An Improved ORB-SLAM3 Visual Slam Algorithm Based on Uniformly Accelerated Lucas–Kanade Optical Flow 2026年的，作者单位是郑州航空工业管理学院电子信息学院，可能也没有那么好。  
它的摘要翻译如下  
本研究针对视觉SLAM系统在相机快速运动、弱纹理和光照变化条件下出现的跟踪不稳定和鲁棒性下降问题。通过将改进的Lucas–Kanade光流方法集成到前端跟踪模块，提出了一种基于ORB-SLAM3的改进视觉SLAM系统。所提方法引入金字塔LK光流来跟踪相邻帧之间的特征点，提高了帧间特征关联的连续性。此外，采用前向-后向一致性检查和几何外点剔除来去除不可靠的光流跟踪，并提高位姿估计精度。改进的跟踪策略在保留ORB-SLAM3原有建图、重定位和闭环框架的同时，提供了更稳定的特征对应关系。实验结果表明，所提方法在具有挑战性的场景中，尤其是在快速运动和低纹理条件下，提高了跟踪鲁棒性和轨迹估计精度，同时保持接近实时的性能。  



SP_SLAM3
项目： https://github.com/fthbng77/SP_SLAM3  
该项目在 ORB-SLAM3 上集成了 SuperPoint、LightGlue，以及可选的 NetVLAD/CosPlace 回环识别模块；同时增加了 LK 光流与 PnP 的跟踪恢复路径，并提供 FP16 推理和 CUDA/CPU 回退机制。  


它的特殊之处在于，不仅替换特征前端，还构建了多级跟踪恢复策略：
$$
\text{LightGlue}
\rightarrow \text{参考关键帧匹配}
\rightarrow \text{LK 光流 + PnP}
\rightarrow \text{重定位}
$$

这里最后两级属于作者 README 所描述的恢复流程，并不意味着原版 ORB-SLAM3 本身没有重定位功能。
项目自述称，在部分 EuRoC 困难序列中，跟踪率从约 50%–58% 提高到约 95%–97%。但仓库也报告了个别序列精度下降，因此不能把这些数字概括为“所有场景都优于 ORB-SLAM3”。它属于开源实现及作者自报结果，目前不能仅凭 README 将其与已发表论文的实验结果等同看待。