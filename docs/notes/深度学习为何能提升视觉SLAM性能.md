比较久没有看rpg组的工作了，最近翻了下rpg组的主页(https://rpg.ifi.uzh.ch/research_vo.html)，发现他们今年在SLAM方向有一篇 ```Why does Deep Learning Improve Visual SLAM? ```的工作，看完也是收获许多，这篇论文给了我解决ORBSLAM3易跟丢问题的新思路，结合论文的视频来看感受会更明显，他们的代码前几天也开源了： https://github.com/uzh-rpg/why_does_deep_learning_improve_visual_slam 

首先简述一下这篇论文：  
作者选取了目前深度学习SLAM具有代表性的三个作品```DROID-SLAM```、```DPVO```、```DPV-SLAM```，他们之间的关系是DROID-SLAM是在降采样后的图像上进行的逐像素的稠密光流估计，DPVO则认为DROID-SLAM计算开销太大，所以DPVO不再每一个像素都跟踪，而是随机采样一些patch进行跟踪，DPVO虽然叫VO但也是有完整的前后端的，DPV-SLAM则是在DPVO基础上增加回环检测和基于回环的全局BA变成更完整的SLAM。  
这些系统都共同依赖```学习得到的光流```、```不确定性估计```以及```循环架构```。  
然后把传统```ORBSLAM3```通过加入深度学习实现的```2D数据关联```与```不确定性估计```达到了和DROID-SLAM、DPVO、DPV-SLAM一样甚至更好的性能，最终得出结论：**基于深度学习的视觉SLAM相较于传统基于几何的视觉SLAM所表现出的性能优势，主要来源于```学习得到的二维数据关联与不确定性```，而非其```循环架构```本身。**  

上面所说的`二维数据关联`就是指在不同图像之间确定哪些二维观测（如像素、特征点或图像块）对应于真实世界中的同一物理点或区域。   
`不确定性估计`影响的是重投影约束的优化权重，其作用类似于协方差的逆（信息矩阵），不确定性越大，权重越小。   
`循环架构`是指后端可以向前端提供反馈，使前端能够利用后端的估计结果进行更新，从而使前端预测与后端估计相互约束、迭代修正，逐步提高整体估计精度。  

论文地址：https://arxiv.org/abs/2607.06023 

下面是论文 `Why does Deep Learning Improve Visual SLAM?` 的全文翻译  

# 深度学习为何能提升视觉SLAM性能？

**作者**：Giovanni Cioffi, Davide Scaramuzza

## 摘要
视觉同时定位与建图（Visual SLAM）是一项成熟的技术，已广泛应用于各类现实场景。然而在低纹理、严重运动模糊、光照不佳等挑战性视觉条件下，其性能仍会出现明显下降。基于深度学习的系统通过将学习得到的二维数据关联与不确定性，和循环架构中的可微分几何优化相结合，性能超越了传统基于几何的方法，达到了当前最优水平。但目前尚不清楚究竟是哪些组件从根本上促成了这一性能提升。本文通过受控实验对这一问题展开实证研究，旨在探究：基于深度学习的系统其优越性能主要源于学习得到的二维数据关联、学习得到的二维数据关联与不确定性的结合，还是循环架构本身？研究结果表明，基于深度学习的视觉SLAM系统的成功，核心在于学习得到的二维数据关联与不确定性，而非其循环架构，这凸显了在这些组件的设计中采用学习范式的必要性。论文录用后代码将开源发布。

**关键词**：SLAM；机器人与自动化中的深度学习；定位；建图

## 补充材料
视频链接：[https://youtu.be/EiuZ7MT0iVc](https://youtu.be/EiuZ7MT0iVc)

## 一、引言
视觉同时定位与建图（VSLAM）技术可在估计相机运动的同时重建周围环境的地图，是机器人导航[1]、自动驾驶[2]、增强现实与虚拟现实（AR/VR）[3]、视障辅助系统[4]以及医疗手术[5]等领域的核心支撑技术。

近三十年来，VSLAM系统普遍采用基于几何计算机视觉的前端-后端架构[6]。在基于特征的方法中，前端通过手工设计的关键点和描述子检测并跟踪视觉测量值，后端则通过光束平差法（BA）最小化重投影误差，估计相机位姿与三维结构。与之相对，直接法跳过显式的特征提取步骤，直接基于像素灰度值进行计算，后端最小化光度误差。尽管这类系统在很多场景下都能实现高精度[6]，但在复杂现实环境中存在固有缺陷：具体而言，基于特征的方法依赖可重复提取的特征与描述子，直接法则假设光度一致性，这使得它们在极低纹理场景[7]、严重运动模糊[8]、高动态范围场景[9]、光照不佳环境[10]或存在动态物体的环境[11]中容易失效。

![输入图片说明](picture/202609111544.png)
> 图1：揭示深度学习提升视觉SLAM性能的原因。(a) 经典基于几何的视觉SLAM依赖手工特征匹配与几何优化；(b) 现代深度SLAM系统具备更优的鲁棒性，但尚不清楚哪些学习组件起到了关键作用；(c) 通过将学习得到的二维数据关联与不确定性集成到经典基于几何的流水线中，我们分离了它们的影响，并证明这两个组件可使经典系统达到当前最优性能。

深度学习（DL）改变了VSLAM的性能格局。早期的端到端方法直接从图像序列回归相机运动[12,13]，但往往难以泛化到训练集之外的视觉条件和运动分布。相比之下，当前性能最优的系统均采用混合范式：它们在循环架构中，将学习得到的视觉前端与几何优化后端相结合[14,15,16]。典型代表是DROID-SLAM[14]，它将基于RAFT的光流网络[17]与几何光束平差相结合。光流网络预测稠密对应关系与置信度估计，为光束平差定义重投影约束；光束平差随后估计相机位姿与三维地图点的深度，再计算更新后的几何光流，反馈回网络以指导下一次迭代。这种循环架构是DROID-SLAM优异性能的核心创新之一。DROID-SLAM是一种稠密方法，会跟踪所有像素，不过图像分辨率会大幅降低。基于这一范式，后续的DPVO、DPV-SLAM等工作证明，采用由随机选取的图像块构成的稀疏表示，也能达到相当的精度。尽管结构存在差异，但这些系统都共同依赖学习得到的光流、不确定性估计以及循环架构。DROID-SLAM、DPVO和DPV-SLAM代表了轨迹估计领域的当前最优水平，也是本文选取的研究对象。尽管近年来利用新型场景表示[18,19,20,21]和3D基础模型[22,23,24]的系统在室内环境稠密重建中取得了惊人的精度，但它们在非结构化室外环境和高速相机运动下的鲁棒性不足。

基于深度学习的VSLAM的成功向领域提出了一个关键问题：深度学习系统的优越性能，主要源于学习得到的二维数据关联、学习得到的二维数据关联与不确定性的结合，还是循环架构本身？回答这一问题至关重要——它决定了未来的VSLAM系统是否应当完全抛弃传统的手工视觉前端，仅在后端优化中应用几何原理，并采用前馈架构。

本文通过受控实证研究给出了这一问题的答案。我们以成熟且高度优化的基于几何的VSLAM系统ORB-SLAM3为基础，将其基于描述子的数据关联模块替换为DROID-SLAM中使用的光流网络，得到了融合学习光流的ORB-SLAM3（ORB-SLAM3-OF）。该系统保留了ORB-SLAM3的经典SLAM主干，同时用学习得到的对应关系替代了手工设计的描述子匹配。此外，在融合学习光流与不确定性的ORB-SLAM3（ORB-SLAM3-OF-U）中，我们利用光流网络预测的不确定性估计，对光束平差中的残差进行加权。这使得我们可以分离并量化学习得到的不确定性的作用——DROID-SLAM、DPVO和DPV-SLAM均利用该不确定性对几何残差加权，且该方法近期已被用于提升挑战性场景下的立体匹配视觉里程计[25]和多传感器融合[26]性能。我们的方法仅在同一SLAM流水线中修改数据关联和不确定性机制，因此可以直接衡量这两个组件能够解释几何型与学习型VSLAM之间多大的性能差距。

我们将标准ORB-SLAM3流水线、ORB-SLAM3-OF、ORB-SLAM3-OF-U与主流的基于学习的系统（包括DROID-SLAM、DPVO和DPV-SLAM）进行对比评估。实验在TartanAir[7]和UZH-FPV[8]两个最具挑战性的基准数据集上开展，这两个数据集包含多样的运动模式和恶劣感知条件，包括低纹理、光照不佳和严重运动模糊。实验结果表明，用学习得到的光流替代手工设计的描述子匹配，可显著提升ORB-SLAM3的性能；此外，加入学习得到的不确定性可进一步提升视觉退化场景下的鲁棒性——在这些场景中，对应关系估计难度大，统一的残差加权不再可靠。最终得到的ORB-SLAM3-OF-U达到了当前最优性能：在分布内数据（TartanAir）上与现代深度VSLAM系统相当，在分布外序列（UZH-FPV）上则显著优于后者。

研究结果表明，配备学习得到的二维数据关联与不确定性的经典前馈SLAM系统，即可实现最优性能。这揭示了一个核心结论：基于深度学习的VSLAM系统的成功，关键在于学习得到的二维数据关联与不确定性，而非其循环架构，凸显了在这些组件设计中采用学习范式的必要性。我们相信本研究的发现将为下一代VSLAM系统的设计提供指导。

如图1所示，本文的主要贡献总结如下：
- 提出了一套用于研究VSLAM中学习型数据关联的受控框架。通过将ORB-SLAM3中基于手工描述子的匹配模块替换为源自DROID-SLAM的学习型光流对应估计器，我们在固定经典ORB-SLAM3流水线的前提下，分离了学习型数据关联的作用。
- 对光束平差中用于残差加权的学习型不确定性进行了系统评估。我们将光流网络预测的不确定性估计融入ORB-SLAM3的光束平差中，量化了其对位姿估计的影响。
- 在最具挑战性的VSLAM基准数据集上开展了全面的实证研究。通过在TartanAir和UZH-FPV上的实验，我们证明学习得到的对应关系与不确定性可显著提升经典VSLAM系统的性能，使ORB-SLAM3-OF-U达到当前最优水平。

## 二、相关工作
VSLAM领域经历了深刻的演进，从早期的概率公式发展到现代空间智能系统。近期出版的《SLAM手册》[6]对这一发展历程进行了全面综述，书中将SLAM不仅定义为一个状态估计问题，更定义为一个涉及因子图[27]、李群[28]和鲁棒优化[29]的多学科挑战。当前VSLAM的研究前沿，正是经典几何方法与深度学习方法的融合。

### 2.1 经典基于几何的SLAM系统
经典基于几何的VSLAM系统，通常按照前端方法分为基于特征的方法和直接法。基于特征的方法（如ORB-SLAM系列[30,31,32]）依赖提取并匹配手工设计的关键点[33]和描述子[34]，通过最小化重投影误差估计相机运动和场景结构。与之相对，DSO[35]等直接法直接基于像素灰度值运算，最小化光度误差。直接法能够生成更稠密的地图，在低纹理环境中表现更优，但对光照变化、卷帘快门伪影和非朗伯表面的敏感度显著更高。此外还存在混合方法，例如SVO[36]，它提取手工设计的关键点并最小化光度误差。

经典系统的后端架构大致可分为基于滤波和基于优化的框架。早期系统如MonoSLAM[37]和计算高效的MSCKF[38]采用扩展卡尔曼滤波（EKF）维护状态向量。但正如文献[6]所述，领域已普遍转向因子图上的非线性最小二乘优化。OKVIS[39]、VINS-Mono[40]等基于优化的系统，可通过光束平差对历史状态进行重处理，具备更优的一致性和精度[41]。

经典基于几何的SLAM的主要优势在于其数学可解释性，以及在资源受限硬件上的高效性。但这类系统在剧烈运动、严重运动模糊或极端光照条件下往往表现不佳。关于这些经典失效模式的全面综述，可参考文献[42]。

### 2.2 基于深度学习的SLAM系统
深度学习的出现为解决经典几何方法的局限性带来了新范式。早期的端到端系统，如DeepVO[12]和TartanVO[13]，尝试直接从图像序列回归相机位姿。这类方法虽然对视觉伪影具备鲁棒性，但难以泛化到未见过的环境。

一种成功的范式是采用混合架构，将学习型前端与可微分几何后端相结合[14,15,16]。D3VO[43]是最早利用深度学习实现鲁棒数据关联、同时保留几何优化的系统之一，不过它未采用可微分后端。DROID-SLAM[14]首创了混合方法，将循环光流网络与可微分光束平差层相结合。通过光束平差模块，系统在受益于光流网络鲁棒数据关联的同时，保证了几何一致性。后续的DPVO[15]和DPV-SLAM[16]进一步完善了这一思路，采用基于稀疏图像块的表示，在保持当前最优精度的同时大幅降低了计算开销。

该领域最新的进展是3D基础模型和神经表示的兴起。iMAP[44]、NICE-SLAM[18,19]等系统利用神经辐射场（NeRF）[45]实现联合跟踪与稠密建图。近年来，高斯溅射SLAM（GSSLAM）[20,21]凭借高保真实时渲染能力受到广泛关注。此外，MASt3r-SLAM[22]、VGGT-SLAM[23,24]等系统基于前馈3D几何基础模型（如MASt3r[46]、VGGT[47]）构建，可通过单次前向传播从未标定图像对中实现稠密三维重建。这些模型利用大规模Transformer预训练解决投影歧义，即使在视觉重叠度极低的情况下也能建立稠密对应关系。

基于深度学习的系统的优势在于对感知挑战的鲁棒性。本文的工作正是连接这两个领域：研究将深度学习系统的鲁棒数据关联与不确定性估计，集成到经典基于几何的VSLAM可靠框架中，会对系统性能产生怎样的影响。

## 三、研究方法
本节介绍用于评估经典基于几何的VSLAM架构中，学习型二维数据关联与不确定性的影响的框架。为回答研究问题，我们系统地将当前最优经典基线系统的数据关联模块，替换为基于深度学习的光流估计器。这种模块化方法在保留几何光束平差后端进行位姿优化的前提下，可实现两种范式的直接对比。本节结构如下：首先说明本研究选取的VSLAM系统的选型依据，其次介绍这些系统的核心架构组件，最后详细阐述将学习型二维数据关联与不确定性模块集成到经典VSLAM流水线的方法。

### 3.1 VSLAM系统选型
选取具有代表性的系统，是本实证研究有效性的关键。尽管众多基于几何和基于深度学习的VSLAM系统，在特定环境或传感器配置下都能实现高性能，但我们优先选择在多样场景下均能保持稳定最优性能的系统。本研究选取的框架，均具备成熟完善的代码库，且是机器人领域公认的基准系统。

对于基于几何的系统，我们采用ORB-SLAM3（具体为ORB-SLAM3官方实现）。ORB-SLAM3被广泛认为是鲁棒性最强的基于几何的VSLAM系统，拥有包含跟踪、局部建图和全局回环闭合的完整流水线。其二维数据关联依赖描述子匹配，是传统SLAM范式的典型代表。用学习型方法替代描述子匹配，可让我们在高度优化的经典方法基础上，量化基于深度学习的数据关联带来的收益。

对于基于深度学习的系统，我们评估DROID-SLAM、DPVO和DPV-SLAM。DROID-SLAM引入了将学习型前端与可微分光束平差层相结合的循环架构，证明了相比端到端方法更优的精度和泛化能力。后续工作DPVO和DPV-SLAM扩展了这一概念，采用稀疏图像块表示提升了计算效率。这些系统目前代表了轨迹估计精度的当前最优水平。尽管新兴的基于3D基础模型和神经表示的方法在室内场景中展现了惊人的精度和稠密重建能力，但它们往往难以满足高速机动或非结构化室外环境所需的鲁棒性。

### 3.2 基于学习的VSLAM系统
DROID-SLAM在帧图上运行，图中的边代表图像间的共视关系。对于每条边，架构提取特征图并构建相关体，以评估视觉相似性。DROID-SLAM的光流网络是一个基于卷积GRU的更新算子，可迭代预测光流修正量及对应的置信度权重，随后传入可微分稠密光束平差层，优化相机位姿和逐像素深度。优化后的相机位姿和深度用于计算新的光流预测，作为光流网络的输入之一。DROID-SLAM的循环结构是其成功的原因之一。DROID-SLAM最终通过光束平差优化关键帧和三维地图点的完整轨迹。在实验中，我们还评估了禁用光束平差的版本DROID-VO。

DROID-SLAM依赖稠密光流图，导致计算和内存开销较高。为解决效率瓶颈，DPVO被提出作为DROID-SLAM的稀疏版本。DPVO不对每个像素预测稠密光流，而是跟踪跨时间的稀疏图像块集合。这些图像块通过随机采样得到，研究表明这一策略相比传统关键点检测器效果出人意料地好。DPVO采用二分图像块图表示图像块与帧之间的关系，其循环更新算子包含时间卷积和全局消息传递层，用于在图像块图的边之间传播信息。DPVO运行速度更快，内存需求更低，同时保持了具有竞争力的精度。

DPV-SLAM通过引入高效的回环闭合和全局优化，将DPVO扩展为完整的SLAM框架。深度SLAM面临的一大挑战是CUDA操作的串行特性，这往往导致后端优化期间帧率下降。DPV-SLAM通过维护单一共享图像块图解决了这一问题，图中同时包含局部里程计因子和长距离回环闭合因子。系统采用两种回环闭合机制：邻近回环闭合和经典回环闭合。邻近回环闭合利用预测的光流和相机位姿检测回环，并将长距离邻近因子插入图像块图中用于全局光束平差。经典回环闭合则利用图像检索（如BoW2[48]）和CPU上的位姿图优化，修正显著的尺度漂移。本文中我们启用邻近回环闭合，禁用经典回环闭合模块。DPVO和DPV-SLAM采用与DROID-SLAM相同的循环光流网络架构。DROID-SLAM、DPVO和DPV-SLAM的共享架构如图2底部所示。

![输入图片说明](picture/202609111545.png)
> 图2：经典ORB-SLAM3架构（上）、集成学习光流与不确定性的ORB-SLAM3架构（中），以及DROID-SLAM、DPVO、DPV-SLAM的通用架构（下）示意图。

### 3.3 将学习型数据关联集成到ORB-SLAM3
ORB-SLAM3是一款基于特征的VSLAM系统，设计用于在多样室内外环境中实时运行。它采用FAST角点作为关键点，ORB作为描述子，每帧输入图像都会提取关键点和对应的描述子。系统架构围绕三个并行主线程构建：跟踪、局部建图和回环闭合。所有任务（跟踪、建图、重定位、回环检测）均使用ORB特征，保证了效率。跟踪线程通过将ORB描述子与局部地图匹配，并使用仅运动光束平差优化相机位姿，实现每帧的相机定位。局部建图线程处理新的关键帧，通过局部光束平差优化局部重建结果。系统会慷慨地生成关键帧以保证探索过程中的跟踪鲁棒性，但后续会执行严格的剔除策略，移除冗余信息，得到紧凑可跟踪的地图，支持长时间运行。回环闭合线程随每个新关键帧检测回环；当检测到回环时，系统计算7自由度相似变换以修正累积的尺度漂移，并在本质图上执行位姿图优化。该稀疏子图保持了全局一致性，同时在大尺度环境下仍保持计算高效。对于单目相机，ORB-SLAM3采用基于模型选择的自动初始化流程：并行计算平面场景的单应矩阵和非平面场景的基础矩阵，通过启发式方法选择最合适的模型，确保仅在存在足够视差时才生成可靠的初始地图。最初版本仅支持单目，后续直到ORB-SLAM3的迭代版本扩展了系统能力，支持立体相机、RGB-D传感器和惯性测量单元（IMU）。

为分离学习型数据关联的贡献，我们的集成方案保证ORB-SLAM3的基础系统设计（跟踪、建图和回环闭合线程）保持不变，仅将二维对应引擎替换为DROID-SLAM中的光流网络。ORB-SLAM3的系统架构如图2顶部所示。本文中我们采用单目模式。

#### 3.3.1 光流网络推理
取自DROID-SLAM的光流网络，在TartanAir数据集上预训练。推理时，输入图像被转换为灰度图，并下采样至80×60分辨率（原始TartanAir分辨率的1/8）。特征网络计算特征图，进而推导得到4维相关体；上下文网络同时提取上下文特征。推理的核心是3×3卷积GRU（ConvGRU），用于迭代优化光流估计。

与标准DROID-SLAM实现不同，我们以零光流作为初始值，消除对先验运动模型的依赖。因此，用于从相关体提取特征的对应场为恒等映射。ConvGRU的输入包括相关特征、诱导光流（当前对应关系与初始零光流先验的差值）以及上下文特征，输出为光流修正量，即对当前对应场的修正和置信度图。ConvGRU迭代运行，直到平均光流修正量低于0.0625（约等于原始图像分辨率下0.5像素），或达到最大20次迭代。最终的光流估计通过双线性插值上采样至原始图像分辨率。

#### 3.3.2 特征匹配流程
在标准ORB-SLAM3跟踪线程中，与前一帧（或关键帧）关键点关联的三维地图点，通过匀速运动模型重投影到当前帧，随后在重投影位置周围的局部搜索窗口内，通过比较ORB描述子寻找匹配。这些匹配作为仅运动光束平差的输入，优化当前相机帧的位姿。如果帧间跟踪失败（即光束平差中的内点数量低于阈值，本文实验设为7），系统尝试帧到关键帧的定位；如果定位也失败，系统进入丢失状态，尝试使用BoW2在全局地图上定位当前相机。

在我们提出的ORB-SLAM3-OF和ORB-SLAM3-OF-U变体中，我们替换了描述子匹配模块。对于源帧上与二维关键点关联的三维地图点$(u_s, v_s)$，我们利用网络预测的光流$(f_u, f_v)$，确定其在目标帧上的预测位置$(u_t, v_t)$：
$$(u_t, v_t) = (u_s + f_u, v_s + f_v)$$
随后我们在$(u_t, v_t)$周围2像素半径内，与最近的特征建立对应关系；如果该半径内不存在特征，则标记该地图点在当前帧不可见。这一过程同时应用于帧间跟踪和帧到关键帧定位。

此外，我们利用学习型光流网络，在局部建图线程的关键帧之间建立特征对应关系，前提是关键帧对的时间间隔在5帧以内；超过该时间阈值，系统回退到标准的基于词袋的匹配方法。底层匹配机制与跟踪模块的帧间、帧到关键帧跟踪流程一致。在ORB-SLAM3-OF变体中，匹配满足前述跟踪模块的几何和距离准则即被接受；在ORB-SLAM3-OF-U变体中，我们增加了有效性要求：仅当候选匹配的预测光流置信度超过0.3的阈值时，才被视为有效。这些建立的特征匹配随后用于新三维地图点的三角测量。ORB-SLAM3-OF和ORB-SLAM3-OF-U的系统架构如图2中部所示。

#### 3.3.3 光束平差中的学习型不确定性
在标准ORB-SLAM3系统中，仅运动光束平差中重投影误差的权重，根据特征提取所在的图像金字塔层级分配（原始图像分辨率权重为1.0，更高层级、更低分辨率的权重更低）。ORB-SLAM3采用8个金字塔层级，每一层图像分辨率按1.2倍系数降低。与之相对，在ORB-SLAM3-OF和ORB-SLAM3-OF-U中，我们仅在原始图像分辨率下提取FAST角点。

ORB-SLAM3在光束平差过程中采用基于$\chi^2$检验的外点剔除策略，显著性水平为0.05。$\chi^2$检验执行4次，每次在优化器迭代10次之后进行；未通过检验的点被标记为外点，从后续优化器迭代中移除。

在ORB-SLAM3-OF中，所有重投影误差项均分配统一权重1.0；在ORB-SLAM3-OF-U中，我们利用光流网络预测的置信度图，对光束平差中的重投影误差进行加权，使得后端可以降低网络不确定区域中对应关系的权重。所有版本的光束平差均采用Huber损失函数和$\chi^2$检验。

由于网络同时估计光流及其对应的不确定性，因此不确定性公式本质上与学习得到的数据关联空间绑定。因此，将经典的基于ORB的匹配与这种学习得到的不确定性相结合，在方法学上是不一致的。

## 四、实验
我们评估了ORB-SLAM3、ORB-SLAM3-OF、ORB-SLAM3-OF-U、DROID-VO、DROID-SLAM、DPVO和DPV-SLAM的性能，详见第三节。这些方法在TartanAir和UZH-FPV数据集上进行测试，这两个数据集因包含剧烈运动、大光流和多变光照条件，成为VSLAM的标准基准。评估的主要目标是比较预测相机轨迹的精度，为此我们采用平移绝对轨迹误差（$ATE_T$，单位：米）和旋转绝对轨迹误差（$ATE_R$，单位：度）作为主要评估指标[50]。这些指标通过Umeyama方法[49]确定的7自由度相似变换，将估计轨迹与真值对齐后计算得到。每个VSLAM系统的参数均针对各数据集专门调优。每个VSLAM系统运行3次，报告平均ATE。除非另有说明，每个系统处理序列中的所有帧，报告的轨迹误差为所有帧的平均值。实验在运行Ubuntu 22.04的计算机上进行，配置为Intel Core i9 2.3GHz CPU和Nvidia A100 80GB GPU。

### 4.1 TartanAir数据集
#### 4.1.1 实验设置
TartanAir数据集[7]包含多样的模拟环境，涵盖城市、乡村、家居、公共场所以及科幻等室内外场景。每个序列通过定义真值轨迹生成，渲染对应的RGB帧和位姿，同时包含沿轨迹采样的深度、光流、事件、激光雷达和IMU测量等多模态数据。由于其规模达数十万帧，TartanAir数据集已被用于训练本文中使用的当前最优基于深度学习的VSLAM系统（DROID-SLAM、DPVO、DPV-SLAM），也成为训练端到端三维几何重建深度学习方法的标准数据集[46,51]。

本文中，我们使用相关工作中常用的15个测试序列来基准测试VSLAM系统¹，按难度分为简单（ME）和困难（MH）两类。这些测试序列带来了显著挑战，包括大光流位移（主要出现在MH序列中，如图4顶部所示）、动态物体（ME004）、光照突变（ME007）以及近乎全黑环境（MH000，如图5中间行所示）。

> ¹ 我们排除了序列MH004，因为其存在渲染伪影（如表面缺失）。

#### 4.1.2 实验结果
所有测试序列的绝对轨迹误差汇总于表I。此外，图3提供了真值轨迹与ORB-SLAM3-OF-U、以及按$ATE_T$衡量性能最优的基于深度学习的SLAM方法的轨迹俯视图对比。所有预测轨迹均采用文献[49]的方法，基于每个序列的前100帧与真值对齐。

表I：TartanAir数据集上的绝对轨迹误差（平移$ATE_T$、旋转$ATE_R$）。数值越低表示性能越好，加粗项为平移和旋转的最优结果。符号“-”表示SLAM系统未能在整个序列中维持跟踪。学习型ORB-SLAM版本性能优于标准ORB-SLAM3；有无学习不确定性的两个变体性能整体相当；学习型ORB-SLAM版本的性能与深度学习系统持平。

评估指标：$ATE_T$ [m] / $ATE_R$ [deg]   

| 序列 | ORB-SLAM3 | ORB-SLAM3-OF | ORB-SLAM3-OF-U | DROID-VO | DROID-SLAM | DPVO | DPV-SLAM |  
| --- | --- | --- | --- | --- | --- | --- | --- |  
| ME000 | 0.17 / 0.85 | 0.27 / 0.49 | 0.20 / 0.62 | 0.14 / 0.47 | 0.10 / 0.20 | 0.13 / 0.36 | 4.98 / 20.08 |
| ME001 | 0.07 / 0.24 | 0.06 / 0.24 | 0.07 / 0.23 | 0.09 / 0.18 | 0.05 / 0.10 | 0.04 / 0.14 | 0.06 / 0.12 |
| ME002 | 1.84 / 1.65 | 0.15 / 0.35 | 0.24 / 0.41 | 0.14 / 1.31 | 0.13 / 0.32 | 0.11 / 0.15 | 1.49 / 1.51 |
| ME003 | 2.42 / 4.45 | 1.11 / 0.41 | 0.69 / 0.62 | 1.17 / 1.37 | 1.15 / 1.28 | 0.41 / 0.45 | 1.31 / 5.44 |
| ME004 | - | 1.79 / 3.95 | 1.20 / 3.39 | 0.84 / 0.76 | 0.90 / 0.90 | 0.42 / 0.59 | 0.52 / 0.88 |
| ME005 | 0.10 / 0.91 | 0.10 / 0.91 | 0.09 / 1.08 | 0.09 / 0.66 | 0.10 / 0.59 | 0.13 / 0.33 | 0.21 / 0.95 |
| ME006 | - | 0.61 / 1.14 | 0.57 / 0.64 | 0.57 / 0.92 | 0.45 / 1.10 | 1.00 / 0.58 | 9.22 / 2.50 |
| ME007 | 0.05 / 0.28 | 0.10 / 0.43 | 0.08 / 0.36 | 0.24 / 0.79 | 0.08 / 0.25 | 0.19 / 0.66 | 1.06 / 5.69 |
| MH000 | 1.17 / 2.82 | 0.64 / 0.96 | 0.51 / 1.28 | 0.31 / 0.62 | 0.07 / 0.26 | 0.52 / 1.41 | 0.53 / 1.62 |
| MH001 | 0.09 / 1.30 | 0.06 / 0.69 | 0.04 / 0.46 | 0.44 / 1.01 | 0.39 / 0.75 | 0.04 / 0.49 | 0.04 / 0.42 |
| MH002 | - | 0.09 / 0.40 | 0.06 / 0.33 | 0.07 / 0.11 | 0.02 / 0.06 | 0.03 / 0.11 | 1.34 / 4.66 |
| MH003 | - | 0.08 / 0.82 | 0.11 / 0.70 | 0.05 / 0.50 | 0.01 / 0.20 | 0.08 / 0.25 | 0.04 / 0.28 |
| MH005 | - | 0.98 / 1.39 | 0.45 / 0.89 | 0.53 / 0.79 | 0.52 / 0.77 | 0.16 / 0.26 | 0.65 / 1.96 |
| MH006 | - | 0.28 / 1.35 | 0.24 / 1.08 | 0.16 / 0.40 | 0.17 / 0.51 | 0.08 / 0.29 | 0.48 / 3.82 |
| MH007 | - | 0.86 / 1.64 | 0.61 / 0.96 | 0.83 / 0.33 | 0.09 / 0.16 | 0.25 / 0.28 | 4.51 / 5.79 |
| 平均值 | - | 0.48 / 1.01 | 0.34 / 0.87 | 0.38 / 0.61 | 0.28 / 0.50 | 0.24 / 0.42 | 1.76 / 3.72 |

![输入图片说明](picture/202609111546.png)
> 图3：TartanAir数据集中8个序列的轨迹俯视图。对比了真值轨迹，与ORB-SLAM3-OF-U以及按$ATE_T$衡量性能最优的基于深度学习的SLAM方法的轨迹。所有预测轨迹均采用文献[49]的方法，基于每个序列的前100帧与真值对齐。

集成了学习光流（无论是否带不确定性）的ORB-SLAM3变体，性能显著优于标准ORB-SLAM3。这种性能差距在困难（MH）序列中最为明显：标准ORB-SLAM3仅能完成7个序列中的2个。这些序列的特点是帧间光流位移大、光照条件恶劣，两者都会降低ORB描述子匹配的可靠性。

在标准ORB-SLAM3算法中，连续帧之间的特征匹配依赖匀速运动模型，得到特征在当前帧位置的初始预测；为了保持计算效率，描述子匹配的搜索被限制在这些预测坐标周围的局部区域。在VSLAM系统中，对当前帧所有描述子进行穷举搜索在计算上是不可行的。然而，MH序列中存在的大加速度和由此产生的高光流位移，往往会违背匀速假设，导致先验预测不准确，搜索窗口错过真实的特征对应关系，最终造成跟踪失败。图4顶部的图证实了这一点：MH序列（蓝色）的平均光流幅度始终高于ME序列（橙色）。图4中部对比了简单序列ME007和困难序列MH003的50%、75%和95%分位数，进一步说明了这一点：标准ORB-SLAM3在ME007中与学习版本性能相当，但在MH003中完全丢失跟踪。

![输入图片说明](picture/202609111554.png)  
![输入图片说明](picture/202609111555.png)
> 图4：连续帧间光流幅度分析。UZH-FPV序列的光流幅度高于TartanAir序列。顶部：光流幅度超过阈值x的像素占比；中部：TartanAir数据集的简单序列ME007和困难序列MH003的50%、75%、95%分位数对比；底部：UZH-FPV数据集的前向相机序列Indoor Forward 7和45度相机序列Indoor 45 3的类似分位数对比。

困难序列的另一个特点是光照条件具有挑战性。图5展示了光照良好环境（序列ME004，顶部）和低光照无纹理区域（序列MH001，中部）中，基于光流的特征匹配及预测置信度。即使在无纹理或黑暗区域（传统描述子匹配会失效），光流网络仍能保持高置信度预测。因此，在MH001序列中，ORB-SLAM3-OF-U的$ATE_T$和$ATE_R$相比标准ORB-SLAM3均提升了55%。

![输入图片说明](picture/202609111557.png)  
![输入图片说明](picture/202609111558.png)
> 图5：光流可视化及对应的置信度分数（括号内）。上、中、下三行分别为TartanAir数据集ME004、MH000序列，以及UZH-FPV数据集In. 45 14序列的连续两帧。每个序列可视化了5个高置信度和5个低置信度预测。即使在视觉跟踪困难的无纹理区域，模型仍能以高置信度预测光流。

ORB-SLAM3-OF和ORB-SLAM3-OF-U的性能整体相当，但在特定场景中，引入光流不确定性可带来可衡量的性能提升。例如在ME004序列（包含鱼和移动植被等动态实体的水下环境）中，ORB-SLAM3-OF-U的$ATE_T$相比ORB-SLAM3-OF提升了33%。类似地，在包含茂密植被重复纹理的MH005序列中，光流不确定性显著升高（见图6），此时考虑不确定性可使$ATE_T$提升55%。

![输入图片说明](picture/202609111559.png)
> 图6：TartanAir序列MH005的光流预测置信度分析。顶部：连续帧置信度的50%和75%分位数；底部：中位置信度最低的帧对应的图像与置信度图。

总体而言，学习光流的集成使ORB-SLAM3能够成功处理所有序列，性能接近当前最优的基于深度学习的系统。ORB-SLAM3-OF-U与DPVO最显著的性能差距出现在ME004序列（$ATE_T$分别为1.20 m和0.42 m）。尽管ORB-SLAM3和DPVO都不是专门针对动态环境设计的，但这一结果表明DPVO在这类场景中鲁棒性更强。最后，我们观察到DPV-SLAM的性能下降主要是由于这些环境中回环闭合检测错误导致的。

处理单帧的平均时间（从图像加载到位姿和地图点预测完成）如表III第一行所示。

### 4.2 UZH-FPV数据集
#### 4.2.1 实验设置
UZH-FPV数据集[8]由竞速无人机进行剧烈机动时拍摄的真实室内外序列组成。无人机配备同步的相机和IMU，由专业人类飞行员操控，相机图像以30 Hz录制。序列按难度等级（简单、中等、困难）和相机朝向（前向或45度下视）分类，难度分级主要基于光流幅度。

UZH-FPV数据集被公认为最具挑战性的VSLAM基准之一，其剧烈的相机运动导致光流幅度显著超过TUM-RGBD[52]、EuRoC[53]和TartanAir等成熟数据集。如图4顶部所示，UZH-FPV序列的光流幅度显著高于TartanAir数据集。

实验中，我们选取了跨不同环境和相机配置的代表性序列子集：具体而言，对于室内（45度和前向）和室外（前向）配置，各评估1个简单序列（In. 45 2、In. Forw. 3、Out. Forw. 1）、1个中等序列（In. 45 9、In. Forw. 6、Out. Forw. 3）和1个困难序列（In. 45 14、In. Forw. 7、Out. Forw. 5）。此外，我们还纳入了Out. 45 1，这是室外45度配置中唯一公开真值的序列。

该数据集的真值通过联合优化框架计算得到[54]，该框架最小化视觉、惯性和三维位置残差；其中三维位置约束由机器人全站仪跟踪安装在无人机上的棱镜提供，即使在高速飞行中也能保证高精度参考轨迹。

#### 4.2.2 实验结果
实验评估的所有序列的绝对轨迹误差汇总于表II。相应地，图7展示了真值轨迹，与ORB-SLAM3-OF-U以及按$ATE_T$衡量性能最优的基于深度学习的SLAM方法的轨迹俯视图对比。

表II：UZH-FPV数据集上的绝对轨迹误差（平移$ATE_T$、旋转$ATE_R$）。数值越低表示性能越好，加粗项为平移和旋转的最优结果。符号“-”表示SLAM系统未能在整个序列中维持跟踪；符号“*”表示误差指标未对序列中所有图像计算。学习型不确定性是完成所有序列的必要条件；带学习光流与不确定性的ORB-SLAM版本性能优于深度学习系统。

评估指标：$ATE_T$ [m] / $ATE_R$ [deg] 

| 序列 |ORB-SLAM3 | ORB-SLAM3-OF | ORB-SLAM3-OF-U | DROID-VO | DROID-SLAM | DPVO | DPV-SLAM |  
| --- | --- | --- | --- | --- | --- | --- | --- |  
| In. Forw. 3 | 0.09 / 0.45 | 0.12 / 0.44 | 0.07 / 0.42 | 1.55 / 0.88 | 0.79 / 2.25 | 0.40 / 1.11 | 0.02 / 0.37 |
| In. Forw. 6 | 0.12 / 2.24 | 0.05 / 0.56 | 0.07 / 0.59 | 1.32 / 0.98 | 0.43 / 2.32 | 0.41 / 0.58 | 0.03 / 0.50 |
| In. Forw. 7 | 0.27 / 3.40 | 0.54 / 1.11 | 0.20 / 2.60 | 5.11 / 21.67 | 5.11 / 22.64 | 0.63 / 2.31 | 0.65 / 1.86 |
| In. 45 2 | - | - | 0.24 / 2.13 | 1.09 / 6.93 | 0.06 / 1.61 | 1.06 / 7.42 | 0.92 / 6.67 |
| In. 45 9 * | - | - | 0.32 / 6.11 | 0.90 / 4.39 | 0.15 / 2.12 | 0.81 / 4.45 | 0.71 / 4.48 |
| In. 45 14 * | - | - | 0.64 / 3.90 | 5.27 / 22.41 | 5.26 / 22.05 | 2.79 / 9.24 | 3.46 / 10.09 |
| Out. Forw. 1 | 1.50 / 1.69 | 0.31 / 1.00 | 0.78 / 1.67 | 3.23 / 0.54 | 4.29 / 2.27 | 1.04 / 0.63 | 0.29 / 0.41 |
| Out. Forw. 3 | - | 2.01 / 2.17 | 2.32 / 2.03 | 8.47 / 0.87 | 8.35 / 1.54 | 3.94 / 1.23 | 2.85 / 0.94 |
| Out. Forw. 5 | - | - | 0.72 / 1.43 | 2.28 / 2.59 | 2.34 / 2.63 | 0.99 / 0.60 | 0.77 / 0.66 |
| Out. 45 1 | - | - | 0.98 / 2.91 | 1.91 / 5.17 | 1.91 / 5.26 | 1.69 / 3.27 | 1.06 / 3.44 |
| 平均值 | - | - | 0.63 / 2.38 | 3.11 / 6.64 | 2.87 / 6.47 | 1.38 / 3.08 | 1.08 / 2.94 |

![输入图片说明](picture/202609111605.png)
> 图7：UZH-FPV数据集中4个序列的轨迹俯视图。对比了真值轨迹，与ORB-SLAM3-OF-U以及按$ATE_T$衡量性能最优的基于深度学习的SLAM方法的轨迹。所有预测轨迹均采用文献[49]的方法，基于每个序列的前100帧与真值对齐。

与TartanAir数据集的发现一致，集成学习光流与不确定性可显著提升ORB-SLAM3的性能。这种差距在相机45度下视安装的配置中最为明显：在这些序列中，标准ORB-SLAM3无法完成任何一条轨迹；相比之下，对于前向相机的室内序列，ORB-SLAM3-OF-U的性能提升幅度较小。45度配置尤其具有挑战性，原因在于帧间光流位移大（如图4顶部和底部所示），且当相机正对地面时会出现无纹理区域（如图5底部所示）。

值得注意的是，ORB-SLAM3-OF-U与ORB-SLAM3-OF的性能差异，比在TartanAir实验中显著得多。具体而言，ORB-SLAM3-OF无法完成任何45度序列，以及室外困难序列Out. Forw. 5。在45度朝向中，无人机相对于地面的高速近距离飞行，导致光流置信度非常低（如图8所示）；此外，快速运动使得场景的大部分区域在连续帧之间移出视野，大幅降低了视觉重叠度。

![输入图片说明](picture/202609111607.png)
> 图8：UZH-FPV序列In. 45 2的光流预测置信度分析。顶部：连续帧置信度的50%和75%分位数；底部：中位置信度最低的帧对应的图像与置信度图。

在In. 45 9和In. 45 14序列中，所有版本的ORB-SLAM3均出现跟踪失败，原因是硬件相关问题：两帧记录缺失造成了100毫秒的时间间隔，由此导致的视觉重叠缺失使系统丢失了当前帧的跟踪。因此，对于这些序列，所有系统的误差指标仅分别针对前76%和84%的帧计算。基于深度学习的方法通过匀速运动模型初始化帧位姿，维持了跟踪连续性；在没有视觉测量约束局部光束平差的情况下，这些方法仅传播先验运动模型，而基于ORB-SLAM3的系统则会触发跟踪丢失状态。

总体而言，集成学习光流与不确定性使ORB-SLAM3在这一极具挑战性的数据集上，性能超越了当前最优的基于深度学习的系统。处理单帧的平均时间如表III第二行所示。

表III：TartanAir和UZH-FPV数据集各选取一个序列的运行时间评估（单位：秒）。数值表示处理单帧的平均时间，从图像加载开始，到位姿和地图点预测结束。

单帧平均时间[秒] 

| 序列 |ORB-SLAM3 | ORB-SLAM3-OF | ORB-SLAM3-OF-U | DROID-VO | DROID-SLAM | DPVO | DPV-SLAM |  
| --- | --- | --- | --- | --- | --- | --- | --- |  
| TartanAir ME007 | 0.024 | 0.050 | 0.050 | 0.101 | 0.201 | 0.043 | 0.048 |
| UZH-FPV Ind. Forw. 3 | 0.025 | 0.051 | 0.051 | 0.159 | 0.360 | 0.038 | 0.091 |

## 五、讨论
### 5.1 学习型二维数据关联是深度学习系统性能优越的核心因素吗？
本研究结果提供了有力的实证证据：学习得到的二维数据关联，正是现代基于深度学习的VSLAM系统性能优越的首要原因。尽管基线ORB-SLAM3的性能始终低于基于深度学习的方法，但集成学习光流后，无论底层架构差异如何，ORB-SLAM3的性能都能达到与当前最优深度学习系统相当的水平。

学习型二维数据关联的优势在挑战性场景中最为突出：剧烈运动导致的大光流位移（如UZH-FPV数据集）、恶劣光照或低纹理环境（如TartanAir数据集的MH序列）。在这些情况下，经典描述子匹配算法往往失效，或需要手动调整参数以适配特定环境。本研究证明，学习型前端有效解决了这些挑战，表明下一代VSLAM系统应优先采用学习模块进行数据关联。

此外，基于深度学习的前端减轻了手动参数调优的负担。经典基于几何的流水线依赖大量启发式规则，例如特征提取的像素灰度阈值、描述子匹配的汉明距离限制。找到一套能在多样环境中通用的参数集难度极大，通常需要专业人员操作。相比之下，深度学习技术将挑战从手动调优转向了收集多样且有代表性的训练数据；只要训练数据能反映预期部署场景，学习型前端就能具备更强的泛化鲁棒性。这一方向也在文献[55,56]等近期工作中得到了探索，为提升视觉退化场景下VSLAM的鲁棒性提供了可行路径。

### 5.2 关键在于学习型二维数据关联与学习型不确定性的结合吗？
本评估表明，学习型不确定性估计对于鲁棒定位至关重要，尤其是当底层二维数据关联过程存在噪声时。这一点在UZH-FPV数据集上体现得最为明显：从模拟的TartanAir训练数据到高速真实无人机竞速图像的域偏移，导致光流预测不确定性升高。在这种高噪声场景下，ORB-SLAM3采用的经典外点剔除策略（如$\chi^2$统计检验和鲁棒代价函数，例如Huber范数），往往无法在光束平差过程中充分过滤或降低错误对应关系的权重。

本研究实证证明，融入学习型不确定性可让光束平差考虑二维数据关联固有的随机性。通过根据网络置信度对重投影误差加权，系统达到了固定统计阈值难以实现的鲁棒性水平。因此我们得出结论：对于在视觉挑战性环境中运行的鲁棒VSLAM系统，学习型数据关联结合学习型不确定性是必不可少的。

### 5.3 循环架构是整合这些组件、实现性能超越经典方法的关键机制吗？
本评估的一个核心发现是：DROID-SLAM、DPVO和DPV-SLAM采用的循环架构，并非实现当前最优轨迹估计精度的必要条件。在UZH-FPV数据集上，我们的ORB-SLAM学习变体结合经典ORB-SLAM前馈架构与学习型二维数据关联、不确定性估计，取得了最优性能。

这种优越性能源于：经典ORB-SLAM系统是一套精密的多阶段流水线，具备帧到地图配准、局部建图、复杂关键帧选择和回环闭合功能，每个模块都由大量相互关联的参数调控。关键在于，该架构包含结构冗余，即使存在大量外点测量（例如有噪声的二维数据关联），也能实现准确的轨迹估计。

这表明，现代基于深度学习的VSLAM系统性能背后的根本驱动力，主要是学习型二维数据关联及其对应不确定性的鲁棒性。这一结论为下一代SLAM提供了清晰的设计原则：研究者和工程师可以通过将学习型前端用于数据关联与不确定性估计，结合可解释、计算高效的几何后端，实现当前最优的精度和鲁棒性。

## 六、结论
本文针对基于深度学习的VSLAM系统相比经典几何框架性能优越的架构驱动因素，开展了系统研究。我们以ORB-SLAM3作为经典基线，集成DROID-SLAM的光流网络，回答了核心研究问题：深度学习系统的优越性能，主要源于学习得到的二维数据关联、学习得到的二维数据关联与不确定性的结合，还是循环架构本身？

在TartanAir和UZH-FPV数据集上的实证评估表明，学习得到的二维数据关联，确实是深度学习系统超越经典几何流水线的首要因素。集成学习光流使ORB-SLAM3能够克服传统失效模式，例如大帧间位移、运动模糊和挑战性光照条件等通常导致定位失败的场景。研究结果表明，配备学习型数据关联后，ORB-SLAM3这类经典SLAM架构即可达到当前最优性能。

此外，本研究证实学习型不确定性估计对于鲁棒定位不可或缺。尽管经典外点剔除方法在很多场景下表现良好，但在高噪声场景中往往不足。我们发现，与依赖经典外点剔除方法相比，用学习得到的置信度对重投影误差加权，可显著提升视觉退化场景下的轨迹精度。

综上，研究结果表明：下一代VSLAM架构应当将学习型前端的鲁棒性（用于数据关联与不确定性估计），与经典前馈架构中的几何光束平差相结合。

## 参考文献
[1] Kamak Ebadi, Lukas Bernreiter, Harel Biggie, et al. Present and future of SLAM in extreme environments: The DARPA SubT challenge. IEEE Trans. Robot., 2024.  
[2] Joel Janai, Fatma Güney, Aseem Behl, and Andreas Geiger. Computer vision for autonomous vehicles: Problems, datasets and state of the art. Foundations and Trends in Computer Graphics and Vision, 2020.  
[3] Jakob Engel, Kiran Somasundaram, Michael Goesele, et al. Project aria: A new tool for egocentric multimodal ai research. arXiv preprint arXiv:2308.13561, 2023. Accessed 2026-04-20.  
[4] Patrick Pfreundschuh, Giovanni Cioffi, Cornelius von Einem, et al. Sight guide demonstrates robotics-inspired vision assistance at the cybathlon. Science Robotics, 2025.  
[5] Emma Most, Jonas Hein, Frédéric Giraud, et al. Acquiring submillimeter-accurate multi-task vision datasets for computer-assisted orthopedic surgery. Int. Journal of Computer Assisted Radiology and Surgery, 2025.  
[6] Luca Carlone, Ayoung Kim, Timothy Barfoot, Daniel Cremers, and Frank Dellaert, editors. SLAM Handbook. From Localization and Mapping to Spatial Intelligence. Cambridge University Press, 2026.  
[7] Wenshan Wang, Delong Zhu, Xiangwei Wang, Yaoyu Hu, Yuheng Qiu, Chen Wang, Yafei Hu, Ashish Kapoor, and Sebastian Scherer. Tartanair: A dataset to push the limits of visual slam. In IEEE/RSJ Int. Conf. Intell. Robot. Syst. (IROS), 2020.  
[8] Jeffrey Delmerico, Titus Cieslewski, Henri Rebecq, Matthias Faessler, and Davide Scaramuzza. Are we ready for autonomous drone racing? the uzh-fpv drone racing dataset. In IEEE Int. Conf. Robot. Autom. (ICRA), 2019.  
[9] Mathias Gehrig, Willem Aarents, Daniel Gehrig, and Davide Scaramuzza. Dsec: A stereo event camera dataset for driving scenarios. IEEE Robot. Autom. Lett., 2021.  
[10] Michael Helmberger, Kristian Morin, Beda Berner, Nitish Kumar, Giovanni Cioffi, and Davide Scaramuzza. The hilti slam challenge dataset. IEEE Robot. Autom. Lett., 2022.  
[11] E. Palazzolo, J. Behley, P. Lottes, P. Giguère, and C. Stachniss. ReFusion: 3D Reconstruction in Dynamic Environments for RGB-D Cameras Exploiting Residuals. In IEEE/RSJ Int. Conf. Intell. Robot. Syst. (IROS), 2019.  
[12] Sen Wang, Ronald Clark, Hongkai Wen, and Niki Trigoni. Deepvo: Towards end-to-end visual odometry with deep recurrent convolutional neural networks. In IEEE Int. Conf. Robot. Autom. (ICRA), 2017.  
[13] Wenshan Wang, Yaoyu Hu, and Sebastian Scherer. Tartanvo: A generalizable learning-based vo. In Conf. on Robot. Learning (CoRL), 2021.  
[14] Zachary Teed and Jia Deng. Droid-slam: Deep visual slam for monocular, stereo, and rgb-d cameras. Advances in Neural Information Processing Systems, 34:16558– 16569, 2021.  
[15] Zachary Teed, Lahav Lipson, and Jia Deng. Deep patch visual odometry. arXiv preprint arXiv:2208.04726, 2022. URL [https://arxiv.org/abs/2208.04726](https://arxiv.org/abs/2208.04726). Retrieved on Jan. 4th, 2023.  
[16] Lahav Lipson, Zachary Teed, and Jia Deng. Deep patch visual slam. In Eur. Conf. Comput. Vis. (ECCV), 2024.  
[17] Zachary Teed and Jia Deng. Raft: Recurrent all-pairs field transforms for optical flow. In Eur. Conf. Comput. Vis. (ECCV), 2020.  
[18] Zihan Zhu, Songyou Peng, Viktor Larsson, Weiwei Xu, Hujun Bao, Zhaopeng Cui, Martin R Oswald, and Marc Pollefeys. Nice-slam: Neural implicit scalable encoding for slam. In IEEE Conf. Comput. Vis. Pattern Recog. (CVPR), 2022.  
[19] Zihan Zhu, Songyou Peng, Viktor Larsson, Zhaopeng Cui, Martin R Oswald, Andreas Geiger, and Marc Pollefeys. Nicer-slam: Neural implicit scene encoding for rgb slam. In Int. Conf. on 3D Vision (3DV), 2024.  
[20] Hidenobu Matsuki, Riku Murai, Paul HJ Kelly, and Andrew J Davison. Gaussian splatting slam. In IEEE Conf. Comput. Vis. Pattern Recog. (CVPR), 2024.  
[21] Vladimir Yugay, Yue Li, Theo Gevers, and Martin R Oswald. Gaussian-slam: Photo-realistic dense slam with gaussian splatting. arXiv preprint arXiv:2312.10070, 2023. Accessed 2026-05-06.  
[22] Riku Murai, Eric Dexheimer, and Andrew J Davison. Mast3r-slam: Real-time dense slam with 3d reconstruction priors. In IEEE Conf. Comput. Vis. Pattern Recog. (CVPR), 2025.  
[23] Dominic Maggio, Hyungtae Lim, and Luca Carlone. Vggt-slam: Dense rgb slam optimized on the sl (4) manifold. Conf. Neural Inf. Process. Syst. (NIPS), 2025.  
[24] Dominic Maggio and Luca Carlone. Vggt-slam 2.0: Real-time dense feed-forward scene reconstruction. arXiv preprint arXiv:2601.19887, 2026. Accessed 2026-04-20.  
[25] Yuheng Qiu, Yutian Chen, Zihao Zhang, Wenshan Wang, and Sebastian Scherer. Mac-vo: Metrics-aware covariance for learning-based stereo visual odometry. In IEEE Int. Conf. Robot. Autom. (ICRA), 2025.  
[26] Shibo Zhao, Sifan Zhou, Yuchen Zhang, Ji Zhang, Chen Wang, Wenshan Wang, and Sebastian Scherer. Resilient odometry via hierarchical adaptation. Science Robotics, 2025.  
[27] Frank Dellaert. Factor graphs and gtsam: A hands-on introduction. Georgia Institute of Technology, Tech. Rep., 2012.  
[28] Joan Solà, Jeremie Deray, and Dinesh Atchuthan. A micro Lie theory for state estimation in robotics. arXiv preprint arXiv:1812.01537, 2018. Accessed 2026-04-20.  
[29] Giorgio Grisetti, Rainer Kümmerle, Cyrill Stachniss, and Wolfram Burgard. A tutorial on graph-based slam. IEEE Intel. Transportation Syst. Mag., 2011.  
[30] Raul Mur-Artal, Jose Maria Martinez Montiel, and Juan D Tardos. Orb-slam: A versatile and accurate monocular slam system. IEEE Trans. Robot., 2015.  
[31] Raul Mur-Artal and Juan D Tardós. Orb-slam2: An open-source slam system for monocular, stereo, and rgbd cameras. IEEE Trans. Robot., 2017.  
[32] Carlos Campos, Richard Elvira, Juan J Gómez Rodríguez, José MM Montiel, and Juan D Tardós. Orb-slam3: An accurate open-source library for visual, visual–inertial, and multimap slam. IEEE Trans. Robot., 2021.  
[33] Edward Rosten and Tom Drummond. Machine learning for high-speed corner detection. In Eur. Conf. Comput. Vis. (ECCV), 2006.  
[34] Ethan Rublee, Vincent Rabaud, Kurt Konolige, and Gary Bradski. Orb: An efficient alternative to sift or surf. In Int. Conf. Comput. Vis. (ICCV), 2011.  
[35] Jakob Engel, Vladlen Koltun, and Daniel Cremers. Direct sparse odometry. IEEE Trans. Pattern Anal. Mach. Intell., 2017.  
[36] Christian Forster, Zichao Zhang, Michael Gassner, Manuel Werlberger, and Davide Scaramuzza. Svo: Semidirect visual odometry for monocular and multicamera systems. IEEE Trans. Robot., 2016.  
[37] Andrew J Davison, Ian D Reid, Nicholas D Molton, and Olivier Stasse. Monoslam: Real-time single camera slam. IEEE Trans. Pattern Anal. Mach. Intell., 2007.  
[38] Anastasios I Mourikis and Stergios I Roumeliotis. A multi-state constraint kalman filter for vision-aided inertial navigation. In IEEE Int. Conf. Robot. Autom. (ICRA), 2007.  
[39] Stefan Leutenegger, Simon Lynen, Michael Bosse, Roland Siegwart, and Paul Furgale. Keyframe-based visual–inertial odometry using nonlinear optimization. Int. J. Robot. Research, 2015.  
[40] Tong Qin, Peiliang Li, and Shaojie Shen. Vins-mono: A robust and versatile monocular visual-inertial state estimator. IEEE Trans. Robot., 2018.  
[41] Hauke Strasdat, José MM Montiel, and Andrew J Davison. Visual slam: why filter? Image and Vision Computing, 2012.  
[42] Jakob Engel, Juan D. Tardós, Javier Civera, Margarita Chli, Stefan Leutenegger, Frank Dellaert, and Daniel Cremers. Visual SLAM. In Luca Carlone, Ayoung Kim, Timothy Barfoot, Daniel Cremers, and Frank Dellaert, editors, SLAM Handbook. From Localization and Mapping to Spatial Intelligence. Cambridge University Press, 2026.  
[43] Nan Yang, Lukas von Stumberg, Rui Wang, and Daniel Cremers. D3vo: Deep depth, deep pose and deep uncertainty for monocular visual odometry. In IEEE Conf. Comput. Vis. Pattern Recog. (CVPR), 2020.  
[44] Edgar Sucar, Shikun Liu, Joseph Ortiz, and Andrew J Davison. imap: Implicit mapping and positioning in realtime. In Int. Conf. Comput. Vis. (ICCV), 2021.  
[45] Ben Mildenhall, Pratul P Srinivasan, Matthew Tancik, Jonathan T Barron, Ravi Ramamoorthi, and Ren Ng. Nerf: Representing scenes as neural radiance fields for view synthesis. Communications of the ACM, 2021.  
[46] Vincent Leroy, Yohann Cabon, and Jérôme Revaud. Grounding image matching in 3d with mast3r. In Eur. Conf. Comput. Vis. (ECCV), 2024.  
[47] Jianyuan Wang, Minghao Chen, Nikita Karaev, Andrea Vedaldi, Christian Rupprecht, and David Novotny. Vggt: Visual geometry grounded transformer. In IEEE Conf. Comput. Vis. Pattern Recog. (CVPR), 2025.  
[48] Dorian Gálvez-López and Juan D Tardos. Bags of binary words for fast place recognition in image sequences. IEEE Trans. Robot., 2012.  
[49] Shinji Umeyama. Least-squares estimation of transformation parameters between two point patterns. IEEE Trans. Pattern Anal. Mach. Intell., 2002.  
[50] Zichao Zhang and Davide Scaramuzza. A tutorial on quantitative trajectory evaluation for visual(-inertial) odometry. In IEEE/RSJ Int. Conf. Intell. Robot. Syst. (IROS), 2018.  
[51] Nikhil Keetha, Norman Müller, Johannes Schönberger, Lorenzo Porzi, Yuchen Zhang, Tobias Fischer, Arno Knapitsch, Duncan Zauss, Ethan Weber, Nelson Antunes, et al. Mapanything: Universal feed-forward metric 3d reconstruction. In Int. Conf. on 3D Vision (3DV), 2026.  
[52] Jürgen Sturm, Nikolas Engelhard, Felix Endres, Wolfram Burgard, and Daniel Cremers. A benchmark for the evaluation of rgb-d slam systems. In IEEE/RSJ Int. Conf. Intell. Robot. Syst. (IROS), 2012.  
[53] Michael Burri, Janosch Nikolic, Pascal Gohl, Thomas Schneider, Joern Rehder, Sammy Omari, Markus W Achtelik, and Roland Siegwart. The euroc micro aerial vehicle datasets. Int. J. Robot. Research, 2016.  
[54] Giovanni Cioffi, Titus Cieslewski, and Davide Scaramuzza. Continuous-time vs. discrete-time vision-based slam: A comparative study. IEEE Robot. Autom. Lett., 2022.  
[55] Nico Messikommer, Giovanni Cioffi, Mathias Gehrig, and Davide Scaramuzza. Reinforcement learning meets visual odometry. In Eur. Conf. Comput. Vis. (ECCV), 2024.  
[56] Simone Nascivera, Leonard Bauersfeld, Jeff Delaune, and Davide Scaramuzza. Image-conditioned adaptive parameter tuning for visual odometry frontends. arXiv preprint arXiv:2603.21785, 2026. Accessed 2026-04-15.  