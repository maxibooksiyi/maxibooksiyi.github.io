我原本是想找一篇基于深度学习的SLAM综述性的论文看看，但没有找到合适的，后来发现`SLAM Handbook`的第13章 `Boosting SLAM with Deep Learning` 不就是一个较好的总结么，所以将其转为中文后放上来，便于学习和翻阅。    
我最开始是在rpg组的《Why does Deep Learning Improve Visual SLAM》这篇论文的参考文献里看到SLAM Handbook的，之前一直不知道它的存在，SLAM Handbook是众多大佬合编的一部类似于SLAM教科书的这么一个文档，pdf有600多页，涵盖SLAM的基础理论、基于不同传感器的具体实践，以及其作为空间人工智能的未来发展方向，具体可见https://github.com/SLAM-Handbook-contributors/slam-handbook-public-release ，仓库里有完整SLAM Handbook的pdf可下载。    

![输入图片说明](picture/202611161250.png)  
它的目录如下，它在2024年11月发布了第一部分（Part 1）、2025年3月发布了第二部分（Part 2），2025年5月发布了第三部分（Part 3）。  
- PART I — FOUNDATIONS OF SLAM（SLAM 基础理论）
  - Prelude（导读）
  - 1. Factor Graphs for SLAM（用于 SLAM 的因子图）
  - 2. Advanced State Variable Representations（高级状态变量表示）
  - 3. Robustness to Incorrect Data Association and Outliers（错误数据关联与外点干扰下的鲁棒性）
  - 4. Differentiable Optimization（可微优化）
  - 5. Dense Map Representations（稠密地图表示）
  - 6. Certifiably Optimal Solvers and Theoretical Properties of SLAM（可证明最优的求解方法与 SLAM 的理论性质）

- PART II — SLAM IN PRACTICE（SLAM 实践）
  - Prelude（导读）
  - 7. Visual SLAM（视觉 SLAM）
  - 8. LiDAR SLAM（激光雷达 SLAM）
  - 9. Radar SLAM（雷达 SLAM）
  - 10. Event-based SLAM（事件相机 SLAM）
  - 11. Inertial Odometry for SLAM（用于 SLAM 的惯性里程计）
  - 12. Leg Odometry for SLAM（用于 SLAM 的足式里程计）

- PART III — FROM SLAM TO SPATIAL AI（从 SLAM 到空间人工智能）
  - Prelude（导读）
  - 13. Boosting SLAM with Deep Learning（用深度学习提升 SLAM 性能）
  - 14. Map Representations with Differentiable Volume Rendering（基于可微体渲染的地图表示）
  - 15. Dynamic and Deformable SLAM（动态与可变形环境下的 SLAM）
  - 16. Metric-Semantic SLAM（度量-语义 SLAM）
  - 17. Towards Open-World Spatial AI（迈向开放世界空间人工智能）
  - 18. The Computational Structure of Spatial AI Systems（空间人工智能系统的计算架构）


下面是第13章Boosting SLAM with Deep Learning的完整翻译  

# 第13章 用深度学习提升 SLAM 性能

**作者：** Zachary Teed、Jia Deng、Boris Chidlovskii、Jérôme Revaud、Felix Wimbauer 和 Daniel Cremers  

近年来，随着大规模、高质量数据集的不断出现 [608]，深度神经网络已被广泛应用于图像分割 [690]、光流估计 [278] 和蛋白质结构预测 [388, 528] 等任务。这些方法能够充分利用大规模标注数据，并借助具有强大表征能力的过参数化神经网络，学习从输入数据到相应标签的映射关系。那么，如何将深度学习在这些领域取得的成功拓展到 SLAM 领域，成为一个值得探讨的问题。  

正如前面章节所述，现代 SLAM 系统包含许多相互关联的组件，包括特征检测、特征匹配、外点剔除和重定位。一个有前景的研究方向是使用学习型系统替代其中的单个组件。例如，可以利用大型数据集训练特征检测网络 [267]、描述子网络 [214]、特征匹配网络 [1052, 1137, 971, 1138, 671] 和外点剔除网络 [971]；这些网络往往能够优于相应的传统方法。完成训练后，这些组件可以重新接入完整的 SLAM 流水线，从而构建精度更高、鲁棒性更强的系统。深度神经网络还可以直接从输入图像中预测有用的三维属性，例如单目深度 [91, 1228, 302] 或两帧之间的相对位姿 [1229]。随后，深度或相对位姿信息便可以自然地融入现有 SLAM 系统，例如作为额外的损失项加入因子图 [1229]。

模块化方法存在一个问题：各个组件产生的误差可能相互传递并不断累积。越来越多的研究表明，深度网络能够将流水线中越来越多的环节整合为端到端可训练的模块，其中包括将 BA 等优化问题集成到神经网络层中 [1082, 1068, 1155]（另见第4章）。DUSt3R [1164] 系列工作进一步推进了这一思路：它用一个网络替代完整的传统处理流程，直接从未经标定的图像中预测点图（pointmap，即结构化三维点云的一种参数化表示）。

本章将讨论几种将神经网络融入 SLAM 流程的有前景的方法。本章所介绍的部分工作概览见图13.1。从许多方面来看，这些技术都在尝试结合两类方法各自的优势：有些方法将神经网络预测的深度、位姿和不确定性输入基于优化的 SLAM 流水线；有些方法将端到端学习组件与因子图相结合；还有一些方法则利用经过相应训练的网络，探索帧间运动和三维结构的新型估计方法。

![图13.1 深度学习增强视觉 SLAM 的代表性方法](picture/figure_13_01.png)

**图13.1** 近年来，研究人员开展了大量工作，尝试将深度网络的预测能力引入视觉 SLAM。本章将回顾其中的若干方法。图中包括：(a) D3VO [1229]；(b) MonoRec [1187]；(c) DROID-SLAM [1082]；(d) DPVO [1084]；(e) DUSt3R [1164]；(f) MUSt3R [135]。

这些方法能够显著增强视觉 SLAM，带来更高的精度和鲁棒性，并且通常能够较好地泛化到训练域之外。具体而言，第13.1节回顾如何利用深度学习预测深度和相机位姿；第13.2节讨论其在特征匹配和跟踪中的应用；第13.3节重点介绍如何利用可微分优化实现端到端训练的 SLAM，并介绍 DROID-SLAM——它可以被视为首个成功展示这种集成方式的系统。随后几节将介绍基于 Transformer 的网络架构，这类架构能够直接从未经标定的图像生成点图（PointMap），其中包括 DUSt3R（第13.4节）、MASt3R（第13.5节），以及将这些方法集成到 SLAM 和运动恢复结构（SfM）流程中的相关工作（第13.6节）。本章最后梳理了一些尚待解决的关键问题（第13.7节）。

## 13.1 利用深度学习预测深度和相机位姿

可以训练深度神经网络，使其学习从输入空间 $Z$（例如图像）到标签空间 $X$（例如深度）的映射。现代神经网络由大量可微分层构成，这些层可以组合成端到端可训练的系统。网络参数通过梯度下降及其变体进行优化，所使用的损失函数用于衡量网络预测结果与真实标签之间的匹配程度。

借助现代深度传感器和激光扫描仪，现在已经能够采集大量三维数据。例如，可以使用深度传感器或 LiDAR 采集成对的图像和深度图。此外，还可以利用渲染引擎生成大规模合成三维数据集。如图13.2所示，可以使用这些数据训练神经网络，使其直接从输入图像预测深度或相对相机位姿等三维属性。本节将介绍如何利用这些网络的预测结果来增强 SLAM 系统。

![图13.2 从图像预测深度或相对位姿](picture/figure_13_02.png)

**图13.2** 可以训练神经网络，从单幅输入图像或多幅图像中预测深度、相对位姿等三维属性。这些三维属性可用于增强 SLAM 系统。

### 13.1.1 基于深度学习的深度预测

给定大量图像—深度图对，可以训练神经网络，使其直接从单幅输入图像预测深度（或某种深度参数化表示）。Eigen 等人 [302] 最早展示了利用卷积神经网络从单幅图像预测深度的可行性。此后，随着网络架构不断改进、三维数据集持续扩充，单目图像深度网络也不断取得进展。现代深度网络通常采用预训练视觉 Transformer（Vision Transformer，ViT）作为骨干网络 [280]，再配合卷积解码器对 ViT 提取的低分辨率特征进行上采样，最终得到深度估计 [1162, 480]。为了提升泛化能力，这些网络通常会在包含合成数据和真实数据的多个数据集上联合训练，数据集数量往往超过20个。

深度预测在 SLAM 中具有许多直接应用，尤其是在单目场景下。单目 SLAM 系统通常只能恢复具有一个尺度因子的重建结果，并且容易出现尺度漂移。Yang 等人 [1228] 和 Hu 等人 [480] 展示了利用度量深度预测结果抑制单目 SLAM 尺度漂移的方法。深度预测还可以用于增强系统鲁棒性，避免在纯相机旋转、相机参数变化以及存在动态物体等困难场景下发生跟踪失败 [660]。

此外，视觉 SLAM 系统通常只跟踪一部分稀疏特征点，因此得到的场景重建也是稀疏的。例如，纹理较少的区域在最终点云中几乎不会出现。尽管稀疏点云已经具有实用价值，但机器人导航和自动驾驶等许多下游应用需要稠密重建。下面介绍一些旨在获得更稠密三维重建结果的方法。

**MonoRec：单目稠密重建 [1187]。** 一种将稀疏 SLAM 输出稠密化的方法，是为视频中的每一帧预测稠密深度图。通过将所有像素反投影到三维空间，并利用 SLAM 系统输出的位姿将这些三维点累积到全局参考坐标系中，即可得到稠密重建结果，例如图13.1(b)所示的结果。然而，直接使用深度网络生成的深度图并非最优，原因主要有两点。首先，单目深度网络在相邻帧之间生成的结果往往缺乏几何一致性。其次，许多场景中包含动态物体，这些物体会在静态场景重建结果中产生拖影伪影。MonoRec [1187] 通过为深度网络增加代价体（cost volume）来改善几何一致性，并通过预测运动物体掩膜来过滤动态物体。

为了提高几何一致性，MonoRec [1187] 针对每一帧 $I_t$，构建一个代价体 $C_t(d)$。该代价体由连续多帧 $I_{t'_1},\ldots,I_{t'_n}$ 的信息聚合得到。具体而言，方法在若干离散深度值 $d$ 上计算各像素的光度一致性，并将这些结果聚合为一个三维体。MonoRec 的深度网络同时接收输入图像 $I_t$ 和代价体 $C_t(d)$，并据此预测深度。代价体为网络提供了额外上下文，使其能够生成几何上更加一致的深度结果。

代价体假设世界是静态的，因此当场景中存在运动物体时，会提供错误的信息。为此，MonoRec 还依赖一个额外的掩膜网络，根据代价体预测运动物体分割掩膜 $M_t$。在将预测深度反投影到三维空间时，利用该运动物体分割掩膜过滤动态点。图13.1(b)表明，掩膜模块能够在稠密重建结果中滤除运动物体。

MonoRec 使用 SLAM 系统预测的稀疏三维点进行训练。由于掩膜模块能够从准确的深度信息中获益，而深度模块也能够从准确的动态掩膜中获益，因此联合训练这两个组件可以进一步提升性能，从而获得准确且一致的深度图。

![图13.3 MonoRec 的运动物体掩膜模块](picture/figure_13_03.png)

**图13.3** MonoRec：网络架构中的掩膜模块根据跨时间的亮度不一致性过滤运动物体 [1187]。

**Behind the Scenes（BTS）[1188]。** MonoRec [1187] 生成的稠密点云能够准确表示视频中观测到的三维世界。然而，由于遮挡而未被观测到的区域不会包含在重建的三维场景中。Behind the Scenes（BTS）通过预测体积重建而非深度图来解决这一局限。在 BTS 中，相机视锥内的所有内容都会被重建，包括当前帧中被遮挡的区域。BTS 使用体积密度场 $\phi(\mathbf{x}):\mathbb{R}^3\rightarrow\mathbb{R}^{+}$ 表示场景，该函数将相机视锥中的任意点 $\mathbf{x}$ 映射为一个体积密度 $\sigma$。借助成熟的体渲染技术，可以从这一场景表示合成任意新视角。总体而言，体积重建能够提供额外的有用信息，可服务于许多下游应用，尤其是自动驾驶和机器人领域的应用。

### 13.1.2 基于深度学习的相机位姿预测

与训练神经网络预测深度类似，也可以训练神经网络预测两帧图像或视频序列之间的相机位姿。设 $I_1$ 和 $I_2$ 为一对输入图像，可以设计一个神经网络 $f_\theta$，以这两幅图像为输入，预测从 $I_1$ 到 $I_2$ 的相对相机位姿，即 $f_\theta(I_1,I_2)=T^2_1\in SE(3)$。给定真实位姿 $T^{2*}_1\in SE(3)$，可以定义损失函数

$$
\mathcal{L}_{\mathrm{pose}}=\left\|(T^2_1)^{-1}\,T^{2*}_1\right\|,
\qquad\text{其中 }T^2_1=f_\theta(I_1,I_2).
\tag{13.1}
$$

该损失衡量预测位姿与真实位姿之间的相对变换。也可以定义其他损失，例如最小化旋转角，或者计算预测相对旋转与真实相对旋转的四元数表示之间的距离。

早期的相机位姿估计工作使用神经网络，将两帧图像拼接后作为输入，并回归轴角 [1114] 或欧拉角 [1299] 等相机位姿参数。已知图像对之间的相对位姿后，可以通过连续合成这些位姿来恢复相机的完整轨迹。TartanVO [1167] 通过在输入图像中加入预测光流和相机内参，提高了相对位姿估计能力，从而在下游数据集上获得更好的泛化表现。

双视图位姿预测的一个问题是，相对位姿误差会在较长的视频序列中不断累积。DeepVO [1163] 提出使用循环神经网络，将图像序列作为输入并预测一系列相机位姿。DeepVO 从输入视频序列中提取特征，生成一系列特征图，再使用长短期记忆网络（Long Short-Term Memory，LSTM）处理这些特征图，以预测一系列相机位姿估计。

尽管这些工作展示了令人鼓舞的结果，但与几何信息更深入地嵌入系统中的传统 SFM 或 SLAM 技术相比，直接预测相机位姿通常精度较低 [1082]。此外，这些技术容易对训练数据分布过拟合，因此需要在大量数据集的组合上进行训练，以促进更好的泛化能力。

### 13.1.3 深度和相机位姿的无监督学习

深度和位姿的监督学习需要真实三维数据，而这些数据可能并非总是可用，或者难以获取。事实上，存在一些无需显式三维监督即可训练位姿网络和深度网络的方法。一种常见技术是使用视图合成（view synthesis）作为监督信号 [387, 1299]。给定两幅图像 $I_1$ 和 $I_2$ 及其相对位姿 $T^2_1$，可以利用从 $I_2$ 中采样的像素，生成从 $I_1$ 视角观察到的新图像。

为说明具体过程，设 $\pi_c:\mathbb{R}^3\mapsto\mathbb{R}^2$ 为相机投影函数，用于将三维点映射到二维像素坐标；设 $\pi_c^{-1}:\mathbb{R}^2\times\mathbb{R}^{+}\mapsto\mathbb{R}^3$ 为逆投影函数，用于将带有深度 $d$ 的二维像素反投影到其三维点。给定这两个函数以及相对位姿 $T^2_1$，可以将图像 $I_1$ 中的像素—深度对 $(\mathbf{x}^1,d^1)$ 映射到其在图像 $I_2$ 中的位置：

$$
\mathbf{x}^2=\pi_c\left(T^2_1\pi_c^{-1}(\mathbf{x}^1,d^1)\right)
=\omega_{1\rightarrow2}(\mathbf{x}^1,d^1).
\tag{13.2}
$$

这里暂不考虑遮挡，并将上述映射简记为 $\omega_{1\rightarrow2}$。给定深度图 $d$，可以利用式（13.2）将 $I_2$ 变换到 $I_1$ 的视角，定义变换后的图像为

$$
\widetilde I_2(\mathbf{x})=I_1\bigl(\omega_{1\rightarrow2}(\mathbf{x},d(\mathbf{x}))\bigr),
\tag{13.3}
$$

其中 $I_2(\cdot)$ 表示双线性插值。由于双线性插值关于像素坐标局部可微，因此可以计算合成图像 $\widetilde I_2$ 关于深度和相机位姿的导数。Godard 等人 [387] 展示了利用视图合成损失在立体图像上训练深度网络的方法。后续工作进一步表明，可以使用视图合成监督联合训练深度网络和位姿网络 [1299, 1129]。

**Deep Virtual Stereo Odometry（DVSO）[1228]。** 单目 SLAM 系统的一个局限是，与双目系统相比，它们通常鲁棒性较低，也更容易产生漂移。DVSO 展示了如何使用通过立体图像对之间的视图合成监督训练得到的神经网络深度预测，增强传统视觉里程计系统 DSO [308]。如图13.4所示，DVSO 将神经网络预测的深度作为额外因子加入 DSO，以鼓励网络预测的深度图与 DSO 计算出的深度保持一致。

使用神经网络预测的深度不仅改善了重建质量，也提高了视觉里程计系统所预测位姿的精度和鲁棒性。此外，由于深度预测具有度量尺度，即使只使用单目相机，该方法也能够恢复具有准确尺度的重建结果。这项工作被称为“虚拟双目里程计”，因为在单目应用中，深度网络实质上模拟出了第二个相机的效果。

![图13.4 DVSO 将单目深度预测引入 DSO](picture/figure_13_04.png)

**图13.4** DVSO：将深度神经网络预测的单目深度输入 DSO [308] 等传统 SLAM 方法后，单目方法“Deep Virtual Stereo Odometry”（DVSO）[1228] 获得了精度很高的相机轨迹，其性能可与先进的双目方法相当。深度网络采用立体视频进行自监督训练，显著提高了精度，并使单个运动相机也能够恢复带尺度的重建结果。

**D3VO：用于单目视觉里程计的深度、位姿和不确定性联合预测 [1229]。** 除了预测单目深度，还可以进一步将相机帧间相对运动的预测结果输入传统 SLAM 流水线，从而确保恢复的轨迹与连续帧之间预测的相机运动保持一致。DSO [308] 等直接法视觉 SLAM 方法依赖帧间颜色一致性来推断定位和建图。在真实世界中，这种颜色一致性并不总能得到保证，尤其是在光亮金属表面或玻璃表面等非朗伯表面上，对应点很可能具有不同的颜色。尽管可以显式建立世界反射属性模型，但这样做计算代价很高，很可能难以满足实时运行要求。

![图13.5 D3VO 的深度、位姿和不确定性预测](picture/figure_13_05.png)

**图13.5** D3VO [1229] 将用于位姿、深度和不确定性预测的自监督神经网络与直接法 SLAM 系统 [308] 相结合。网络预测的位姿和深度作为额外因子加入因子图，促使 SLAM 系统的状态变量与神经网络预测结果保持一致。通过将深度学习与因子图相结合，D3VO 同时受益于神经网络的鲁棒性和直接法 SLAM 的精度。图片来自 [1229]。

事实上，可以训练神经网络预测哪些位置的颜色更有可能在不同帧之间保持不变。这些预测结果同样可以输入直接法 SLAM 流水线，从而降低那些预期不满足颜色一致性区域的残差权重。D3VO [1229] 正是以这种方式，将深度网络预测的单目深度、帧间相对相机运动和不确定性输入 SLAM 流水线。如图13.5所示，D3VO 使用通过视图合成损失进行自监督训练的深度网络和位姿网络。网络预测结果以相应因子图项的形式进入前端，同时也以相应损失项的形式进入后端。通过将神经网络预测的深度和位姿与直接法视觉里程计 [308] 相结合，D3VO 能够获得精度很高的相机轨迹，并对单目视觉里程计中常见的失效情形具有较强鲁棒性。基于学习的深度优化模块也已被用于改进特征法 SLAM [514]。

## 13.2 利用深度学习进行特征匹配和光流估计

前面几节介绍了如何利用神经网络直接从输入图像预测深度和相机位姿等三维信息。这种前馈式方法与典型 SLAM 流水线形成对比：在典型 SLAM 流水线中，推断通常被表示为一个优化问题，即根据特征匹配等带噪声的测量值 $z$ 求解 $x_{\mathrm{MAP}}$。

直接预测相机位姿或深度并不是一件容易的事。为了实现这一目标，网络实质上需要从头学习多视图几何知识，例如深度、相机位姿和相机内参之间的关系。另一种思路是，不直接预测状态变量，而是预测测量值 $z$，例如特征匹配结果。

### 13.2.1 学习特征检测器和描述子

间接法 SLAM 依赖特征检测器和描述子，从输入图像中提取稀疏的视觉测量。首先，识别图像中的显著区域，这些区域通常称为关键点；随后，利用每个关键点局部邻域的信息计算向量描述子，以便在不同图像之间匹配关键点。

可以训练神经网络，替代 SLAM 和 SFM 流水线中常用的人工设计特征检测器和描述子。例如，SuperPoint [267] 提出使用卷积神经网络完成两项任务：（1）检测图像中的显著区域；（2）为检测到的关键点分配特征描述子。类似地，Universal Correspondence Network [214] 表明，神经网络生成的特征描述子能够提高下游特征匹配的精度。这类网络通常采用对比损失进行训练：对于能够匹配的点，损失鼓励其特征描述子彼此接近；对于无法匹配的关键点，则鼓励其特征描述子之间保持较大的距离。

### 13.2.2 特征匹配

给定从一对图像中提取的关键点集合，也可以使用神经网络改善图像之间的关键点匹配。SuperGlue [971] 首次提出利用神经网络引导特征匹配的思路。SuperGlue 以从一对输入图像中提取的关键点为处理对象，并通过自注意力和交叉注意力层迭代更新与各关键点关联的特征向量，如图13.6所示。网络输出一个分配矩阵，用于表示第一幅图像中的每个关键点与第二幅图像中各关键点之间的匹配可能性；该矩阵还额外包含一列，用于表示未匹配的关键点。SuperGlue 表明，预测得到的关键点匹配能够提高位姿估计等多种下游任务的精度。LightGlue [671] 通过一系列架构和训练方面的改进，提高了 SuperGlue 的精度和速度。

![图13.6 特征匹配网络中的多头自注意力与交叉注意力](picture/figure_13_06.png)

**图13.6** 特征匹配网络中常用的多头自注意力和交叉注意力示意图，包括 SuperGlue [971]、LightGlue [671] 和 LoFTR [1052]。SuperGlue 和 LightGlue 在与图像关键点关联的特征向量上执行自注意力和交叉注意力；LoFTR 不依赖关键点检测，而是在稠密特征网格上执行自注意力和交叉注意力。

SuperGlue 和 LightGlue 的一个潜在局限是，它们只处理稀疏的图像关键点集合。这样做虽然能够降低计算量，却无法利用完整图像的信息，因此在纹理有限等困难样例中，能够获得的高质量匹配数量可能受到限制。LoFTR [1052] 提出了一种稠密像素匹配网络。与 SuperGlue 和 LightGlue 类似，LoFTR 也利用了自注意力和交叉注意力（图13.6）。为了降低计算量，LoFTR 首先在低分辨率特征网格上进行稠密匹配，然后在更高分辨率下细化预测结果。

这些系统生成的特征匹配结果可以直接作为视觉测量及其对应因子，集成到间接法 SLAM 系统中。当传统特征描述子不可靠时，深度特征匹配能够提高 SLAM 系统的鲁棒性。

### 13.2.3 光流与 RAFT

光流与特征匹配问题密切相关。光流的任务是估计一对图像帧之间逐像素的运动。这种逐像素运动，也就是光流场，可以作为基于因子图的视觉 SLAM 系统中的测量值。

最初，光流被表述为一个优化问题，其代价函数平衡两个项：数据项和正则化项。数据项鼓励视觉上相似的图像区域对齐，而正则化项则鼓励光流场满足物理上合理的运动约束。近年来，深度学习已成为一种有前景的替代方案 [278, 1051, 502, 907]。本节介绍其中一种方法 RAFT [1081]（图13.7），因为它是 DROID-SLAM [1082]（第13.3节）的基础。更新近的光流网络通过引入多头注意力和 Transformer 模块 [494]，在 RAFT 的基础上取得了进一步改进；这些模块如图13.6所示。

图13.7展示了 RAFT 的整体设计。RAFT 将深度学习与传统的一阶优化方法结合起来。首先从输入图像中提取特征，然后利用这些特征构建一个四维相关性体（correlation volume）。光流场初始化为零，随后利用当前光流估计从相关性金字塔中进行查询。相关性特征与当前光流场估计一起输入卷积 GRU，由其生成光流场更新量，同时更新隐藏状态。RAFT 使用带有真实光流标注的合成数据集组合进行训练 [743, 278]，但在真实数据上也表现出良好的泛化能力 [757]。

![图13.7 RAFT 光流网络架构](picture/figure_13_07.png)

**图13.7** RAFT（Recurrent All Pairs Field Transforms）光流网络架构。网络使用两个残差网络从输入图像中提取特征，然后通过计算图像 $I_1$ 和图像 $I_2$ 的特征之间所有两两内积，构建相关性体。从初始化为零的光流场开始，RAFT 迭代地利用当前光流估计查询相关性金字塔，并通过循环卷积 GRU 更新光流估计。

**特征提取器。** 特征提取器用于将输入图像编码为低分辨率稠密特征图。RAFT 使用一对特征提取器：（1）外观编码器 $g_\theta$；（2）上下文编码器 $c_\theta$。二者都将尺寸为 $(h_{\mathrm{in}},w_{\mathrm{in}},3)$ 的输入图像映射为形状为 $(h,w,c)$ 的低分辨率特征图，其中 $c$ 是特征通道数。默认情况下，RAFT 提取的特征分辨率为输入图像的 $1/8$，即 $(h,w)=(h_{\mathrm{in}}/8,w_{\mathrm{in}}/8)$，不过有些其他网络会采用更高的分辨率。

**相关性金字塔。** 外观特征用于构建多分辨率相关性金字塔。相关性体是一个四维张量，其形状为 $h\times w\times h\times w$，其中 $h$ 和 $w$ 是前面定义的外观特征图的尺寸。相关性体 $C$ 通过计算 $g_\theta(I_1)$ 中所有像素与 $g_\theta(I_2)$ 中所有像素之间的内积构建：

$$
C_{ijkl}(I_1,I_2)=\left\langle g_\theta(I_1)_{ij},g_\theta(I_2)_{kl}\right\rangle
=\sum_m g_\theta(I_1)_{ijm}\cdot g_\theta(I_2)_{klm}.
\tag{13.4}
$$

通过将空间维度展平，并对第一个参数进行转置，这一操作可以实现为一次矩阵乘法，因此能够充分利用 GPU 上高度优化的计算能力。RAFT 并非只使用单个相关性体，而是构建多分辨率相关性金字塔。该金字塔通过对相关性体的最后两个维度迭代执行平均池化得到，形成一个包含四层的金字塔 $\{C^0,C^1,C^2,C^3\}$，其中第 $l$ 层体 $C^l$ 的形状为 $h\times w\times h/2^l\times w/2^l$。

**相关性查询。** RAFT 定义了一个查询算子，使用当前光流估计 $f$ 从相关性金字塔中索引特征（图13.8）。对于 $g_\theta(I_1)$ 中的给定像素 $(u,v)$，光流场 $f$ 用于沿光流向量计算其在 $I_2$ 中的估计对应位置：

$$
(u',v')=f(u,v)+(u,v).
$$

随后，RAFT 在 $(u',v')$ 周围构建一个大小为 $(2r+1)\times(2r+1)$ 的邻域网格：

$$
\mathcal{N}(u',v')=\{(u'+\Delta u,v'+\Delta v)\mid \Delta u,\Delta v\in\{-r,\ldots,r\}\},
\tag{13.5}
$$

其中 $r$ 是定义查询半径的超参数。利用该邻域网格，通过双线性插值从 $C^0$ 中查询特征。对于低分辨率层 $C^l$，则使用以缩放后的对应位置 $\mathcal{N}(u'/2^l,v'/2^l)$ 为中心的邻域网格进行查询。如图13.8所示，将各层特征拼接起来，形成最终特征向量；该向量同时包含描述小位移的高分辨率特征和描述大位移的粗尺度信息。

![图13.8 RAFT 的相关性查询算子](picture/figure_13_08.png)

**图13.8** RAFT 相关性查询算子。该图展示了查询操作的一维切片。对于当前光流估计，RAFT 构建一个局部邻域，并从相关性金字塔的每一层提取特征，随后将这些特征展平并拼接。

**更新算子。** RAFT 使用权重共享的更新算子，从零光流场开始估计光流场序列 $(f^1,\ldots,f^N)$。在每次更新中，算子都会产生一个更新方向，并将其作用于当前估计，以得到下一次估计：

$$
f^{k+1}=\delta f^k+f^k.
$$

更新算子采用基于 GRU [217] 的门控激活单元，并将其中的线性层替换为卷积层。卷积能够使信息在图像空间内传播；权重共享和有界激活则有助于收敛到固定点。每次迭代接收以下四个输入（每个输入均为二维特征图）：（1）前一次迭代的隐藏状态；（2）上下文特征；（3）当前光流估计；（4）由查询算子得到的相关性特征。这些特征被输入卷积 GRU，后者输出更新后的隐藏状态和光流更新量 $\delta f^k$。

### 13.2.4 将光流作为视觉测量

在静态场景中，两帧图像之间的光流是深度和相机位姿的函数。为说明这一点，设 $I_i$ 和 $I_j$ 是两幅图像，其相机位姿 $T_i^w$ 和 $T_j^w$ 已知（这里表示相机坐标系到世界坐标系的变换）。给定一个深度为 $d$ 的像素 $(u,v)$，可以先将像素 $(u,v)$ 反投影到深度 $d$ 对应的三维点，再将该三维点从坐标系 $i$ 变换到坐标系 $j$，最后投影到相机 $j$ 上，由此计算诱导光流：

$$
\hat f(u,v)=\pi\left(T_i^j\cdot\pi^{-1}(u,v,d)\right)-(u,v),
\qquad T_i^j=(T_j^w)^{-1}\cdot T_i^w.
\tag{13.6}
$$

其中，$\pi:\mathbb{R}^3\mapsto\mathbb{R}^2$ 将三维点投影到二维像素坐标；逆投影函数 $\pi^{-1}:\mathbb{R}\times\mathbb{R}^2\mapsto\mathbb{R}^3$ 则根据深度 $d$ 将像素坐标 $(u,v)$ 反投影为其三维坐标。

这里假设使用针孔相机。不过，如果在预处理阶段根据已知的畸变模型去除畸变，也可以使用具有径向畸变或切向畸变的复杂相机模型。为方便书写，将 $\pi$ 和 $\pi^{-1}$ 扩展为向量化形式，使其能够作用于由像素 $(u,v)$ 构成的稠密 $h\times w$ 网格。这样，光流场可以表示为

$$
h_{ij}(T_i^w,T_j^w,d_i)
=\pi\left(T_i^j\cdot\pi^{-1}(u,v,d_i)\right)-\begin{bmatrix}u\\v\end{bmatrix},
\tag{13.7}
$$

其中，$d$ 被视为一个 $h\times w$ 的稠密深度图。

### 13.2.5 根据光流估计位姿和深度

我们可以利用因子图反向解决这一问题：使用光流估计结果求解深度和相机位姿。考虑图像集合 $\{I_1,\ldots,I_n\}$，并设 $G$ 为一个图，其边连接具有光流估计结果的图像（图13.9(a)）。因此，$(i,j)\in G$ 表示我们已经获得图像 $I_i$ 和 $I_j$ 之间的光流估计。将帧 $I_i$ 和 $I_j$ 之间的光流估计记为测量值 $z_{ij}$（由于帧图中的每条边对应一个因子，为方便起见，我们使用二元组 $(i,j)$ 对因子进行索引），并令状态变量 $x$ 由位姿 $(T_1^w,\ldots,T_n^w)$ 和稠密深度图 $(d_1,\ldots,d_n)$ 构成。这样，可以构建一个关于状态变量的代价函数，用来描述在给定状态变量时应该观测到的光流：

$$
J(x)\triangleq\sum_{(i,j)\in G}
\left\|z_{ij}-h_{ij}(T_i^w,T_j^w,d_i)\right\|^2_{\Sigma_{ij}},
\tag{13.8}
$$

其中，测量预测函数 $h_{ij}$ 已在式（13.7）中定义。

该代价函数对应图13.9(b)中的因子图，其中每个因子涉及三个状态变量：源图像的位姿、目标图像的位姿以及源图像的深度。关于参数化方式，有几点需要说明：在实践中，最好使用逆深度对深度变量进行参数化，因为这样能够得到更好的代价函数局部近似。由于位姿是流形状态变量，因此还应使用局部参数化形式 $\exp(\xi_i^\wedge)T_i^w$。

![图13.9 光流帧图与光流因子图](picture/figure_13_09.png)

**图13.9** 光流帧图（左）和光流因子图（右）。

## 13.3 可微分束调整与 DROID-SLAM

我们可以使用 RAFT（或其他现成方法）计算光流，然后通过最小化一个最小二乘优化问题来求解位姿和深度。单独采用这种方式并不能取得很好的效果。光流网络是针对光流任务训练的，而不是针对三维重建或位姿估计任务训练的。因此，其损失函数未必能够很好地刻画 SLAM 真正关心的目标，尤其是相机位姿的精度。第二个问题是，光流网络的输出可能包含外点，而代价函数对所有像素赋予了相同的权重。

一种解决方案是将光流等中间表示作为输入，送入可微分优化层。利用第4章介绍的技术，可以通过优化层执行反向传播，从而对这一中间表示进行监督，并进一步训练网络权重。此外，还可以让网络输出相应的置信度权重，以进一步调整优化问题的代价函数形态。为更具体地说明这一思路，回顾第1章的内容，因子图对应的代价函数形式为

$$
J(x)\triangleq\sum_i\|e_i(x_i)\|^2_{\Sigma_i}
=\|e(x)\|^2_{\Sigma},
\qquad e_i(x_i)=z_i-h_i(x_i).
\tag{13.9}
$$

其中，$e_i$ 是误差向量，表示世界模型与观测测量之间的差异。误差向量 $e_i$ 通常表示重投影误差（间接法）或光度误差（直接法）。

我们不必直接对误差进行建模，而是可以使用神经网络生成误差及其对应的置信度。可以将神经网络定义为函数 $e_\theta$，它把当前状态 $x$（例如位姿）和测量值 $z$（例如图像）映射为误差向量 $e\in\mathbb{R}^m$，并以类似方式对协方差进行参数化。将学习得到的函数 $e_\theta$ 和 $\Sigma_\theta$ 代入代价函数，可将其改写为

$$
J(x)\triangleq\|e_\theta(z,x)\|^2_{\Sigma_\theta(z,x)},
\tag{13.10}
$$

从而允许神经网络调整代价函数的形态。

BANet [1068] 是较早将 BA 集成到端到端可训练架构中的工作之一，其方法是在神经网络提取的特征图上定义光度误差。本节将介绍 DROID-SLAM [1082] 和 DPVO [1084]。这两种方法都以光流作为中间表示，构建使用可微分 BA 的 SLAM 和视觉里程计（VO）系统。

### 13.3.1 DROID-SLAM 架构

DROID-SLAM 的架构（图13.10）复用了 RAFT 的许多组件。它接收两个输入：输入图像序列 $(I_1,\ldots,I_n)$，以及一个帧图 $G$，该帧图的边连接具有共同可见区域的图像对。网络输出一系列位姿和深度估计。

**特征提取与视觉相似性。** 网络的输入是帧序列 $(I_1,\ldots,I_n)$ 和帧图 $G$。与 RAFT 类似，DROID-SLAM 使用两个特征提取器：上下文编码器 $c_\theta$ 和外观编码器 $g_\theta$。二者都是残差网络，输出分辨率为输入图像 $1/8$ 的特征。随后，使用外观特征，按照 RAFT 的方式构建一组相关性金字塔。对于帧图中的每条边 $(i,j)$，都根据图像 $I_i$ 和 $I_j$ 的外观特征之间的相关性构建一个相关性金字塔。因此，如果帧图中共有 $E$ 条边，就会构建 $E$ 个相关性金字塔。

![图13.10 DROID-SLAM 架构](picture/figure_13_10.png)

**图13.10** DROID-SLAM 架构：从 $N$ 幅输入图像中提取特征，并据此构建 $E$ 个相关性体（帧图中每条边对应一个相关性体）。更新算子对帧图中的每条边对称地执行操作。在每次迭代中，更新算子使用当前位姿 $T_1,\ldots,T_n$ 和深度 $d_1,\ldots,d_n$ 的估计值，从相关性金字塔中查询特征。相关性特征和隐藏状态用于生成光流修正量 $\delta f$ 及置信度权重 $w$，以此参数化代价函数。随后执行若干次高斯—牛顿更新，得到位姿和深度更新量。

**更新算子。** 更新算子作用于帧图 $G$，以生成全局位姿和深度更新。帧图中的每条边 $(i,j)$ 都关联一个相关性金字塔 $C_{ij}$ 和一个隐藏状态 $q_{ij}$。隐藏状态 $q_{ij}$ 由源帧 $I_i$ 的上下文特征初始化。

在更新算子的每次迭代中，使用当前位姿和深度估计，根据式（13.7）定义的测量函数，计算帧图中每条边所对应的诱导光流。与 RAFT 类似，更新算子是一个卷积 GRU；不同之处在于，这里会针对帧图中的每条边分别复制一份更新算子。在每次迭代中，更新算子使用以下信息：（1）隐藏状态；（2）相关性特征；（3）光流特征；（4）前一次迭代的残差。利用这些信息生成更新后的隐藏状态。更新后的隐藏状态用于预测测量误差 $\delta f_{ij}$（例如光流场更新量）以及与之关联的置信度图 $w_{ij}$。

**可微分束调整。** 利用误差估计和置信度图，可以构建如下形式的非线性最小二乘（NLS）代价函数：

$$
J(x)\triangleq\sum_{(i,j)\in G}
\left\|\delta f_{ij}-\left[h_{ij}(x_{ij})-h_{ij}(x^0_{ij})\right]\right\|^2_{\Sigma_{ij}}.
\tag{13.11}
$$

其中，将 $w_{ij}$ 转换为块对角矩阵，以此构造协方差矩阵：$\Sigma_{ij}=\operatorname{diag}(w_{ij})$；$x^0_{ij}$ 则是本次迭代开始时的初始位姿和深度估计。该代价函数表达的意思是：我们希望更新状态变量，使测量函数 $h_{ij}(x_{ij})$ 的变化量 $h_{ij}(x_{ij})-h_{ij}(x^0_{ij})$ 与网络预测的误差 $\delta f_{ij}$ 相匹配。权重 $w_{ij}$ 使网络能够进一步控制优化问题的形态：网络可以提高其更有把握的图像区域的权重。深度和相机位姿通过展开高斯—牛顿迭代进行更新。利用第4章介绍的技术，可以对每一次高斯—牛顿迭代执行反向传播，从而实现网络的端到端训练。

**训练。** DROID-SLAM 使用合成数据集 TartanAir [1166] 进行训练，该数据集包含真实深度和相机位姿。训练过程采用位姿损失和光流损失的加权组合。位姿损失惩罚网络预测位姿与真实位姿之间的差异；类似地，光流损失惩罚由预测位姿和深度诱导的光流（式（13.6））与由真实位姿和深度诱导的光流之间的差异。

### 13.3.2 DROID-SLAM 推理

网络采用原位（in-place）设置进行训练，即接收固定数量的帧作为输入。若要在在线场景中运行，则需要进行一些修改，因为在线场景下帧图是动态的，新帧会不断加入，也会不断移除。

**运动筛选。** 在初始化阶段，选择具有足够运动的帧非常重要。DROID-SLAM 使用一种简单的探测方法，根据相对于上一关键帧的运动来筛选帧。若 $I_{t-1}$ 是上一关键帧，$I_t$ 是新输入帧，则构建只包含一条边 $I_t\rightarrow I_{t+1}$ 的帧图，然后运行更新算子计算光流修正量 $\delta f$。如果 $\delta f$ 的幅值低于某一阈值，就丢弃该帧；否则保留该帧。

**初始化。** 当累积了足够数量的帧后，DROID-SLAM 尝试进行初始化。它构建一个帧图，使每一帧都与其时间邻近帧相连，然后运行若干次更新算子迭代。尽管这种初始化策略很简单，但在所有基准数据集上都表现良好。当然，在纯旋转的情况下，这种策略会失效。

**前端。** 每当加入一帧新图像，就会向帧图中添加边以包含该新帧。关键帧与前两帧之间始终会双向添加时间边。系统还利用诱导光流计算所有关键帧之间的距离，并在共同可见区域较大的帧之间添加新边。DROID-SLAM 还采取措施避免添加过多边，例如对相邻边应用非极大值抑制。

**全局优化。** DROID-SLAM 还使用后端进程联合优化完整帧图。首先，在时间上相邻的帧之间添加边；随后，利用当前位姿和深度估计，计算所有帧对之间的光流。如果光流低于某一阈值，就将长距离边添加到图中。这些长距离边能够实现中等范围的回环闭合，前提是系统漂移尚未严重到无法匹配。然而，DROID-SLAM 不包含重定位模块，因此无法闭合那些漂移很大的大范围回环。如图13.11所示，利用中等范围回环闭合进行全局优化，可以显著提高估计轨迹的精度。

![图13.11 全局优化前后的轨迹对比](picture/figure_13_11.png)

**图13.11** EuRoC 基准数据集中 V1_02 medium 场景的估计轨迹与真实轨迹对比。全局优化将均方根绝对轨迹误差（ATE）从16.5 cm降低到1.2 cm。

### 13.3.3 推广到其他传感器模态

因子图的表述方式使 DROID-SLAM 很容易推广到 RGB-D 和立体视频，而且无需重新训练网络。除 RGB-D 和立体视频之外，这种方法还被推广到视觉惯性 SLAM [864] 和事件相机 [760]。

**RGB-D 视频。** 对于深度视频，只需增加一个因子，鼓励预测深度接近传感器测得的深度即可。传感器深度估计通常是稀疏的，因此这一约束只作用于具有有效传感器读数的像素，从而得到更新后的代价函数：

$$
J(x)\triangleq
\sum_{(i,j)\in G}\|z_{ij}-h_{ij}(x)\|^2
+\sum_i\|\bar d_i-d_i\|^2_{\Sigma_d}.
\tag{13.12}
$$

其中，$\bar d_i$ 是传感器深度观测值，$\Sigma_d$ 是传感器协方差矩阵，它以对角矩阵形式表示，对于缺失的传感器深度值，其对应位置置零。

**立体视频。** 将方法推广到立体视频并不困难。在立体场景中，每个输入由一组时间同步的左、右图像帧构成，这些图像来自一个立体相机系统。假设左右相机帧之间的相对位姿已知。DROID-SLAM 只需将左右图像帧都添加到帧图中，并为每一帧左图像添加一条连接其对应右图像的边。优化过程中，左右图像帧之间的相对位姿保持固定。图13.12表明，使用立体图像对能够改善 DROID-SLAM 的性能；此外，全局优化也能够带来性能提升。

![图13.12 DROID-SLAM 单目与双目版本的比较](picture/figure_13_12.png)

**图13.12** DROID-SLAM 单目和双目版本在有无全局优化情况下的性能比较。DROID-SLAM 在 TartanAir 验证集的32个序列上运行，图中绘制了绝对轨迹误差（ATE）小于不同阈值的轨迹所占比例。立体图像帧能够显著改善性能，部分原因在于它解决了尺度漂移问题。单目系统和双目系统都能从全局优化中获益。

### 13.3.4 深度 Patch 视觉里程计（DPVO）

Deep Patch Visual Odometry（DPVO）[1084] 与 DROID-SLAM 密切相关，但它处理的是稀疏图像块（patch），而不是稠密图像帧。这不仅在计算效率方面具有优势，也能够提高精度。

**Patch 图。** DPVO 以图像块而不是完整图像帧为处理对象，并使用 patch 图这一数据结构来存储图像块与图像之间的关联。patch 图是一个二部图，用于表示各个图像块的生命周期；图中的边连接图像块和图像帧。

每个图像块都被表示为从其提取图像中获得的一个正视平面。因此，每个图像块只需使用一个（逆）深度值进行参数化。为了在不同帧之间重新投影图像块，需要更新测量函数：

$$
h_{ij}\left(T^w_{s(i)},T^w_j,d_i\right)
=\pi\left(T^{j}_{s(i)}\cdot\pi^{-1}(u,v,d_i)\right)-\begin{bmatrix}u\\v\end{bmatrix},
\tag{13.13}
$$

其中，$i$ 是图像块索引，$s(i)$ 是源帧索引，即提取图像块 $i$ 的帧的索引；$u$ 和 $v$ 是该图像块的像素坐标，$d_i$ 是一个标量深度值，并在整个图像块范围内共享。

![图13.13 DPVO 的 Patch 图](picture/figure_13_13.png)

**图13.13** DPVO 的 patch 图：每个图像块都会随时间被持续跟踪。更新算子为图中的每条边输出光流修正量 $\delta f$，图中以误差向量表示。

**Patch 提取。** 每幅新输入图像都会经过特征编码器和上下文编码器处理，二者输出分辨率为输入图像 $1/4$ 的特征。随后随机采样 patch 中心，并构建 $3\times3$ 的 patch，其中像素间距为1个像素（这里的1个像素指提取后特征图分辨率下的像素，因此实际对应原始图像中的4个像素）。DPVO 使用一种非常简单的方法构建 patch 图：每个 patch 都与时间步半径为 $r$ 范围内的所有帧相连。通过选择更多 patch 并延长其生命周期，可以在计算量和精度之间进行权衡。

**更新算子。** 更新算子作用于 patch 图中的边。与 RAFT 和 DROID-SLAM 类似，DPVO 使用的更新算子也是一个循环式权重共享单元，但它引入了若干新组件。除了跨 patch 生命周期执行时间卷积外，它还使用聚合层，在不同帧和不同 patch 之间汇集特征。更新算子为每条边输出光流更新量 $\delta f$ 及相应的置信度权重 $w$。利用式（13.7）作为测量函数，可以据此构建代价函数，并通过展开两次高斯—牛顿（GN）迭代得到位姿和深度更新量。

**推理。** DPVO 首先累积图像帧以进行初始化。当累积到指定数量的帧后，DPVO 通过运行若干次更新算子迭代完成初始化。此后，每当加入一帧新图像，就从新帧中提取图像块，并向 patch 图中添加边：既添加从先前 patch 指向新帧的前向边，也添加从新 patch 指向先前帧的后向边。接下来运行更新算子，以细化深度和位姿估计。与 DROID-SLAM 类似，DPVO 也采用关键帧机制，以确保优化窗口具有足够大的范围。

**回环闭合与全局优化。** DPVO 纯粹是一个视觉里程计系统，无法在优化窗口之外执行回环闭合。Deep Patch Visual SLAM（DPVS）[672] 在 DPVO 的基础上增加了全局优化和回环闭合功能。DPVS 借助重定位模块执行长距离回环闭合，并基于邻近性检测执行短距离回环闭合。与 DROID-SLAM 不同，DPVS 能够在单块 GPU 上保持实时运行性能。

## 13.4 DUSt3R

如前面几节所述，从较高层次来看，现代 SLAM 系统可以被描述为由一系列步骤组成的流水线：首先，获取不同帧之间的像素对应关系，这一过程可能涉及关键点、图像块或稠密光流；然后，建立与状态变量 $x$（例如相机参数和深度图）及观测对应关系相关联的因子图；最后，求解能够使整体代价函数 $J(x)$ 最小化的状态变量更新量。需要注意的是，在更广泛的 SFM 场景中，待估计的相机参数还包括每个相机的内参标定；而在 SLAM 场景中，通常假设这些参数已知。在前面的章节中，我们已经看到，可以将基于学习的方法插入上述各个步骤中（例如使用神经网络估计光流），但整个 SLAM 流水线整体上仍然高度依赖人工设计，并且相当复杂。

最近出现了一种新型的基于学习的方法。DUSt3R [1164] 不再将 SLAM 问题分解为一系列独立步骤，而是尝试让神经网络一次性解决所有步骤：仅给定图像，网络便直接输出相机位姿、稠密深度图，甚至相机内参，无需任何显式求解器或迭代算法。需要注意的是，这类网络的应用范围远远超出 SLAM，因为它们不对输入图像之间的时间关系作任何假设，因此也可以更广泛地用于 SFM 和稠密三维重建。

然而，要求一个网络仅凭可能多达数千帧的图像重建大型场景，目前看来仍然难以实现。实际中，DUSt3R 只解决三维重建问题的一个局部版本，即仅处理两幅输入图像。正如后文将要介绍的，为了根据一组局部三维重建结果实现 SLAM（或大规模三维重建），最终仍然需要某种形式的因子图。与之前方法的区别在于，DUSt3R 的输出信息更加丰富，从而简化并拓展了 SLAM 系统的能力，使其鲁棒性大幅增强，并能够支持动态变焦等新功能。

**概述。** 简而言之，DUSt3R 能够利用未经标定、位姿未知的相机执行稠密、无约束的立体三维重建。其核心组件是一个网络，该网络仅凭一对图像，就能回归稠密且准确的场景表示，而不需要关于场景或相机的先验信息（甚至不需要相机内参）。最终得到的场景表示基于三维点图，点图具有丰富的属性，能够同时包含：（a）场景几何结构；（b）像素与场景点之间的关系；（c）两个视点之间的关系。仅凭这一输出，就能够直接提取几乎所有场景参数（即相机参数和场景几何结构）。这是因为网络联合处理输入图像和生成的三维点图，从而学习强大的几何与形状先验；这些先验与多视图立体视觉中常用的先验相似，例如由纹理、阴影或轮廓推断形状 [997]。

**点图（Pointmap）。** 我们将稠密二维三维点场记为点图 $X\in\mathbb{R}^{W\times H\times3}$。将其与分辨率为 $W\times H$ 的对应 RGB 图像 $I$ 关联后，$X$ 形成了图像像素与三维场景点之间的一一映射，即对于所有像素坐标 $(i,j)\in\{1,\ldots,W\}\times\{1,\ldots,H\}$，都有 $I_{i,j}\leftrightarrow X_{i,j}$。这里假设每条相机射线只与一个三维点相交，即忽略半透明表面的情况。

给定相机内参 $K\in\mathbb{R}^{3\times3}$，可以直接根据真实深度图 $D\in\mathbb{R}^{W\times H}$ 得到观测场景的点图 $X$：

$$
X_{i,j}=K^{-1}D_{i,j}[i,j,1]^\top.
$$

这里，$X$ 表示在相机坐标系中的点图。下文将相机 $n$ 的点图 $X^n$ 表示在相机 $m$ 的坐标系中，记为 $X^{n,m}$：

$$
X^{n,m}=h^{-1}\left(P_mP_n^{-1}h(X^n)\right),
\tag{13.14}
$$

其中，$P_m,P_n\in SE(3)$ 分别是图像 $m$ 和图像 $n$ 对应的世界坐标系到相机坐标系的位姿变换；函数 $h:(x,y,z)\mapsto(x,y,z,1)$ 是齐次映射，$h^{-1}:(x,y,z,1)\mapsto(x,y,z)$ 是其逆映射。

### 13.4.1 用于广义立体重建的网络

**问题定义。** 我们构建一个网络，通过直接回归的方式解决广义立体重建问题。网络 $f$ 的输入是两幅 RGB 图像 $I_1,I_2\in\mathbb{R}^{W\times H\times3}$，输出是两个对应的点图 $X_{1,1},X_{2,1}\in\mathbb{R}^{W\times H\times3}$，以及与之关联的置信度图 $C_{1,1},C_{2,1}\in\mathbb{R}^{W\times H}$。需要注意的是，两个点图都表示在图像 $I_1$ 的同一个坐标系中。这一点与现有方法有着根本区别，但也带来了多个重要优势（见第13.4.3节）。

**网络架构。** 如图13.14所示，该网络由两个相同的分支组成，每个分支对应一幅输入图像，并分别包含一个图像编码器、一个解码器和一个回归头。首先，两个输入图像通过同一个权重共享的 ViT 编码器 [280] 以孪生方式进行编码，得到两个 token 表示 $F^1$ 和 $F^2$：

$$
F^1=\operatorname{Encoder}(I_1),\qquad F^2=\operatorname{Encoder}(I_2).
$$

随后，网络在解码器中对这两组表示进行联合推理。解码器是一个配备交叉注意力机制的通用 Transformer 网络。因此，每个解码器模块依次执行自注意力（一个视图中的每个 token 关注同一视图中的 token）、交叉注意力（一个视图中的每个 token 关注另一视图中的所有 token），最后将 token 输入多层感知机（MLP）。重要的是，在解码器处理过程中，两个分支之间会持续共享信息。这对于输出正确对齐的点图至关重要。具体而言，每个解码器模块都会关注另一分支中的 token：

$$
G^{1}_{i}=\operatorname{DecoderBlock}^{1}_{i}(G^{1}_{i-1},G^{2}_{i-1}),
$$

$$
G^{2}_{i}=\operatorname{DecoderBlock}^{2}_{i}(G^{2}_{i-1},G^{1}_{i-1}),
$$

其中，$i=1,\ldots,B$，$B$ 是解码器的模块数量；初始 token 为 $G^1_0:=F^1$ 和 $G^2_0:=F^2$。这里，$\operatorname{DecoderBlock}^{v}_{i}(G^1,G^2)$ 表示分支 $v\in\{1,2\}$ 中的第 $i$ 个模块，$G^1$ 和 $G^2$ 是输入 token，其中 $G^2$ 来自另一分支。最后，每个分支都使用独立的回归头，将解码器 token 集合映射为点图及其对应的置信度图：

$$
X_{1,1},C_{1,1}=\operatorname{Head}_1(G^1_0,\ldots,G^1_B),
$$

$$
X_{2,1},C_{2,1}=\operatorname{Head}_2(G^2_0,\ldots,G^2_B).
$$

需要指出的是，这种通用架构并未显式施加任何几何约束。因此，点图不一定对应任何物理上合理的相机模型（不过在实践中，它们通常能够很好地符合相机几何）。相反，我们让网络学习训练集中存在的所有相关先验，而训练集只包含几何一致的点图。采用通用架构能够利用强大的预训练技术，最终取得超越现有特定任务架构的性能。

![图13.14 DUSt3R 网络架构](picture/figure_13_14.png)

**图13.14** 网络架构。场景的两个视图 $(I_1,I_2)$ 首先通过共享 ViT 编码器以孪生方式编码。随后，得到的 token 表示 $F^1$ 和 $F^2$ 被送入两个 Transformer 解码器，并通过交叉注意力持续交换信息。最后，两个回归头分别输出对应的点图和置信度图。需要特别注意的是，两个点图都表示在第一幅图像 $I_1$ 的坐标系中。网络使用简单的回归损失进行训练（式（13.17））。图片来自 [1164]。

### 13.4.2 回归损失与置信度感知损失

**三维回归损失。** 唯一的训练目标是在三维空间中执行回归。设真实点图为 $\hat X_{1,1}$ 和 $\hat X_{2,1}$，它们根据式（13.14）得到；此外，设 $D^1,D^2\subseteq\{1,\ldots,W\}\times\{1,\ldots,H\}$ 是两幅图像中具有真实标注的有效像素集合。对于视图 $v\in\{1,2\}$ 中的有效像素 $i\in D^v$，回归损失定义为欧氏距离：

$$
\ell_{\mathrm{regr}}(v,i)
=\left\|\frac{1}{z}X_i^{v,1}-\frac{1}{\bar z}\hat X_i^{v,1}\right\|.
\tag{13.15}
$$

为了处理预测结果与真实标注之间的尺度模糊性，我们分别使用缩放因子 $z=\operatorname{norm}(X^{1,1},X^{2,1})$ 和 $\bar z=\operatorname{norm}(\hat X^{1,1},\hat X^{2,1})$ 对预测点图和真实点图进行归一化。这两个因子都表示所有有效点到原点的平均距离：

$$
\operatorname{norm}(X^1,X^2)
=\frac{1}{|D^1|+|D^2|}
\sum_{v\in\{1,2\}}\sum_{i\in D^v}\|X_i^v\|.
\tag{13.16}
$$

**置信度感知损失。** 在实际场景中，有些三维点的定义不明确，例如天空中的点或半透明物体上的点。更一般地说，图像中的某些部分通常比其他部分更难预测。因此，我们联合训练网络，使其为每个像素预测一个分数，用于表示网络对该像素的置信程度。最终训练目标是在所有有效像素上使用式（13.15）定义的置信度加权回归损失：

$$
\mathcal{L}_{\mathrm{conf}}
=\sum_{v\in\{1,2\}}\sum_{i\in D^v}
\left(C_i^{v,1}\ell_{\mathrm{regr}}(v,i)-\alpha\log C_i^{v,1}\right),
\tag{13.17}
$$

其中，$C_i^{v,1}$ 是像素 $i$ 的置信度分数，$\alpha$ 是控制正则化项的超参数 [221]。为了确保置信度严格为正，通常定义

$$
C_i^{v,1}=1+\exp(c_i^{v,1})>0,\qquad c_i^{v,1}\in\mathbb{R}.
$$

这样做能够迫使网络在更困难的区域进行外推，例如仅由单个视图覆盖的区域。使用这一目标训练网络 $f$，无需显式监督即可估计置信度分数。图13.15展示了输入图像对及其对应输出的示例。

![图13.15 DUSt3R 在训练中未见过的场景上的重建示例](picture/figure_13_15.png)

**图13.15** 在训练期间从未见过的两个场景上的重建示例。从左至右依次为：RGB 图像、深度图、置信度图和重建结果。上方场景展示网络 $f(I^1,I^2)$ 的原始输出；下方场景展示全局对齐（第13.4.4节）后的结果。图片来自 [1164]。

### 13.4.3 下游应用

点图输出所具有的丰富属性，使我们能够恢复所有场景参数，具体如下。

**恢复相机内参。** 根据定义，点图 $X_{1,1}$ 表示在图像 $I_1$ 的坐标系中。因此，可以通过求解一个简单的优化问题来估计相机内参。我们假设主点近似位于图像中心，且像素为正方形，因此只需估计焦距 $f_1^*$：

$$
f_1^*=\arg\min_{f_1}
\sum_{i=0}^{W}\sum_{j=0}^{H}
C_{i,j}^{1,1}
\left\|
(i',j')-f_1\frac{(X_{i,j,0}^{1,1},X_{i,j,1}^{1,1})}{X_{i,j,2}^{1,1}}
\right\|,
$$

其中，$i'=i-W/2$，$j'=j-H/2$。基于 Weiszfeld 算法 [878] 等快速迭代求解器，可以通过少量迭代找到最优焦距 $f_1^*$。对于第二个相机的焦距 $f_2^*$，最简单的方法是对图像对 $(I_2,I_1)$ 执行推理，并在上述公式中使用 $X_{2,2}$ 替代 $X_{1,1}$。

**相对位姿估计。** 一种方法是执行二维匹配，并按照上文所述恢复相机内参，然后估计本质矩阵并恢复相对位姿 [437]。另一种更直接的方法是使用 Procrustes 对齐 [708]，比较点图 $X_{1,1}\leftrightarrow X_{1,2}$（或者等价地比较 $X_{2,2}\leftrightarrow X_{1,2}$），从而获得带尺度的相对位姿 $P^*=\sigma^*[R^*|t^*]$：

$$
P^*=\arg\min_{\sigma,R,t}
\sum_i C_i^{1,1}C_i^{1,2}
\left\|\sigma(RX_i^{1,1}+t)-X_i^{1,2}\right\|^2.
$$

该问题可以通过闭式解求解。然而，Procrustes 对齐对噪声和外点较为敏感。更鲁棒的解决方案是结合 RANSAC [328] 与 PnP [437, 640]。

### 13.4.4 全局对齐

前一节介绍的网络 $f$ 只能处理一对图像。DUSt3R [1164] 还提出了一种简单的后处理优化方法，用于处理更大规模的场景。该方法能够将根据多幅图像预测得到的点图对齐到一个共同的三维空间中。这得益于点图所包含的丰富信息：按照设计，每一对点图都包含两个已对齐的点云，以及对应的像素到三维点映射关系。

**成对图。** 给定某个场景的一组图像 $\{I^1,I^2,\ldots,I^N\}$，首先构建一个连通图 $G=(V,E)$，其中 $N$ 幅图像构成顶点集合 $V$；每条边 $e=(n,m)\in E$ 表示图像 $I^n$ 和 $I^m$ 具有部分共同的视觉内容。为此，可以使用现成的图像检索方法，也可以将所有图像对输入网络 $f$（在 H100 GPU 上，推理耗时约为25 ms），根据图像对的平均置信度衡量其重叠程度，再过滤掉置信度较低的图像对。

**全局优化。** 我们使用连通图 $G$，为所有相机 $n=1,\ldots,N$ 恢复全局对齐的点图 $\{\chi^n\in\mathbb{R}^{W\times H\times3}\}$。为此，首先针对每个图像对 $e=(n,m)\in E$，预测成对点图 $X^{n,n},X^{m,n}$ 及其对应的置信度图 $C^{n,n},C^{m,n}$。为便于表述，定义 $X^{n,e}:=X^{n,n}$ 和 $X^{m,e}:=X^{m,n}$。由于目标是将所有成对预测结果表示在同一个公共坐标系中，因此为每个图像对 $e\in E$ 引入一个成对位姿 $P_e\in\mathbb{R}^{3\times4}$ 和一个缩放因子 $\sigma_e>0$。随后，将问题表示为以下优化问题：

$$
\chi^*=\arg\min_{\chi,P,\sigma}
\sum_{e\in E}\sum_{v\in e}\sum_{i=1}^{HW}
C_i^{v,e}\left\|\chi_i^v-\sigma_eP_eX_i^{v,e}\right\|.
\tag{13.18}
$$

这里略微滥用了符号，$v\in e$ 表示当 $e=(n,m)$ 时，$v\in\{n,m\}$。其基本思想是：对于给定的图像对 $e$，同一个刚体变换 $P_e$ 应当能够同时将两个点图 $X^{n,e}$ 和 $X^{m,e}$ 对齐到世界坐标系中的点图 $\chi^n$ 和 $\chi^m$，因为根据定义，$X^{n,e}$ 与 $X^{m,e}$ 本身就表示在同一个坐标系中。为避免出现所有 $e\in E$ 对应的 $\sigma_e=0$ 这一平凡最优解，还需要施加约束

$$
\prod_{e\in E}\sigma_e=1.
$$

**恢复相机参数。** 对上述框架进行直接扩展，就能够恢复所有相机参数。只需将

$$
\chi_{i,j}^n:=P_n^{-1}h\left(K_n^{-1}D_{i,j}^n[i,j,1]^\top\right)
$$

（即施加式（13.14）中的标准针孔相机模型约束），便可以估计所有相机位姿 $\{P_n\}$、对应的内参 $\{K_n\}$ 以及深度图 $\{D^n\}$，其中 $n=1,\ldots,N$。

## 13.5 MASt3R

DUSt3R [1164] 开创的双视图三维重建先验，通过利用精心整理的三维数据集，为运动恢复结构（SFM）领域带来了范式转变。除了相机内参和相对位姿之外，DUSt3R 还可以从点图中获得可靠的像素对应关系，方法是在某种不变特征空间中寻找互为匹配的对应点 [1164, 295, 990, 1193]。即使存在极大的视角变化，这种方案仍然能够较好地工作，但得到的对应关系不够精确，因而无法达到最优精度。这是一个较为自然的结果，原因有两点：（i）回归本身不可避免地会受到噪声影响；（ii）DUSt3R 从未针对匹配任务进行显式训练。

### 13.5.1 匹配头

基于上述原因，MASt3R 提出在 DUSt3R 的基础上增加第二个输出头，用于生成两个稠密特征图 $D^1$ 和 $D^2$，其维度为 $D^1,D^2\in\mathbb{R}^{H\times W\times d}$：

$$
D^1=\operatorname{Head}^{1}_{\mathrm{desc}}([H^1,H'^1]),
\tag{13.19}
$$

$$
D^2=\operatorname{Head}^{2}_{\mathrm{desc}}([H^2,H'^2]).
\tag{13.20}
$$

该输出头由一个简单的两层 MLP 实现，其中交替使用非线性 GELU 激活函数 [447]。每个局部特征都会被归一化为单位范数。

### 13.5.2 匹配目标

MASt3R 的匹配目标是：鼓励一幅图像中的每个局部描述子，至多与另一幅图像中代表场景内同一三维点的一个描述子相匹配。为此，MASt3R 在真实对应关系集合

$$
\hat{\mathcal M}=\{(i,j)\mid \hat X_i^{1,1}=\hat X_j^{2,1}\}
$$

上使用 infoNCE [1120] 损失：

$$
\mathcal{L}_{\mathrm{match}}
=-\sum_{(i,j)\in\hat{\mathcal M}}
\left[
\log\frac{s_\tau(i,j)}{\sum_{k\in\mathcal P^1}s_\tau(k,j)}
+\log\frac{s_\tau(i,j)}{\sum_{k\in\mathcal P^2}s_\tau(i,k)}
\right],
\tag{13.21}
$$

其中

$$
s_\tau(i,j)=\exp\left[-\tau (D_i^1)^\top D_j^2\right].
\tag{13.22}
$$

这里，$\mathcal P^1=\{i\mid(i,j)\in\hat{\mathcal M}\}$ 和 $\mathcal P^2=\{j\mid(i,j)\in\hat{\mathcal M}\}$ 分别表示两幅图像中参与计算的像素子集，$\tau$ 是温度超参数。需要注意的是，这一匹配目标本质上是一种交叉熵分类损失：与 DUSt3R 中的回归损失不同，网络只有在预测到正确像素时才能获得奖励，而不是在预测到一个邻近像素时也获得奖励。这会强烈促使网络实现高精度匹配。最后，将回归损失与匹配损失相结合，得到最终训练目标：

$$
\mathcal{L}_{\mathrm{total}}=\mathcal{L}_{\mathrm{conf}}+\beta\mathcal{L}_{\mathrm{match}}.
\tag{13.23}
$$

![图13.16 MUSt3R 的重建示例](picture/figure_13_16.png)

**图13.16** MUSt3R 在 Aachen Day-Night [1284] nexus4 序列5（离线，顶部）以及 TUM-RGBD [1045] room 序列（在线，底部）上的定性重建示例。图片来自 [135]。

## 13.6 将 MASt3R 扩展到 SFM 和 SLAM

DUSt3R 和 MASt3R 的设计目标是估计图像对之间的点图。正如前文所述，通过全局优化，可以将 MASt3R 和 DUSt3R 扩展到多帧重建。本节将介绍一些将 MASt3R 集成到完整 SFM 和 SLAM 系统中的工作，这些系统能够重建完整视频序列和大规模图像集合。

### 13.6.1 MASt3R-SfM

由于 MASt3R [642] 能够在一次前向传播中执行局部三维重建和匹配，MASt3R-SfM [289] 提出将其扩展为一个完整集成的 SFM 流水线，以处理完全不受约束的输入图像集合。这些集合的规模可以从单幅图像一直扩展到大型场景，并且可能不存在任何相机运动。由于 MASt3R 本质上只能处理图像对，因此在处理大型图像集合时扩展性较差。为了解决这一问题，MASt3R-SfM 修改了冻结的编码器，使其能够以几乎可以忽略的计算开销执行快速图像检索，从而得到一种关于图像数量具有近线性复杂度、可扩展的 SFM 方法。

得益于 MASt3R 对外点的鲁棒性，该方法能够完全摆脱 RANSAC。SFM 优化分两个连续的梯度下降阶段完成，并且以 MASt3R 输出的冻结局部重建结果为基础：首先，在三维空间中使用匹配损失进行优化；然后，使用二维重投影损失对先前的估计结果进行细化。

### 13.6.2 MUSt3R

MASt3R-SfM 能够顺利处理数十幅图像，但当输入图像数量进一步增加时，DUSt3R 和 MASt3R 的成对处理特性就会从优势变成局限。由于预测得到的点图表示在由每对图像中的第一幅图像定义的局部坐标系中，因此所有预测结果都处于不同的坐标系下。这种设计要求执行一个全局后处理步骤，将所有预测结果对齐到同一个全局坐标系中；如果采用朴素方法，当图像集合规模较大时，这一过程很快就会变得难以处理。这引出了成对方法的二次复杂度问题，以及实时场景下实现快速、鲁棒优化的问题。

尽管 MASt3R-SfM [289] 在一定程度上解决了这些问题，MUSt3R [135] 却采取了不同思路：它设计了一种新架构，能够扩展到任意规模的大型图像集合，并以较高帧率在同一个坐标系中推断对应点图。为实现这一目标，MUSt3R 在 DUSt3R 架构的基础上进行了几项关键修改，即使其具有对称性，并加入工作记忆（working memory）机制，同时只带来有限的额外复杂度。

除了能够在 SFM 场景下离线重建无序图像集合之外，该模型还能够处理稠密视觉里程计（VO）和 SLAM 任务。后两者旨在针对运动相机记录的视频流，在线预测相机位姿和三维结构。MUSt3R 可以无缝利用记忆机制覆盖这两种场景，无需改变网络架构；同一个网络能够以任务无关的方式运行，完成上述任一任务（见图13.16）。

### 13.6.3 MASt3R-SLAM

本章最后介绍另一种提升 MASt3R 可扩展性的方法。MASt3R-SLAM [789] 是一个实时 SLAM 框架，它将 MASt3R 的双视图三维重建先验作为统一基础，用于跟踪、建图和重定位，如图13.17所示。MASt3R-SfM [289] 在离线场景下将这些先验应用于无序图像集合的 SFM；而 SLAM 接收的是增量式数据，必须保持实时运行，因此需要低延迟匹配、谨慎的地图维护以及高效的大规模优化方法。

一方面，MASt3R-SLAM 采用了 SLAM 系统 [1080, 1081] 中的滤波和优化技术，并在前端对点图进行局部滤波，以便后端执行大规模全局优化。另一方面，与 MASt3R 类似，它不对每幅图像的相机模型作任何假设，只要求所有射线都通过一个唯一的相机中心。这使其成为一个实时稠密单目 SLAM 系统，能够使用通用且随时间变化的相机模型重建场景。在给定标定信息的情况下，MASt3R-SLAM 在轨迹精度和稠密几何估计方面展示了最先进的性能。

![图13.17 MASt3R 双视图预测与实时单目稠密 SLAM 的重建结果](picture/figure_13_17.png)

**图13.17** 稠密单目 SLAM 系统在 Burghers 序列 [1296] 上的重建结果。利用左侧展示的 MASt3R 双视图预测结果，该系统能够在未知相机模型的情况下实时实现全局重建 [789]。

## 13.7 进一步阅读与近期趋势

深度学习 SLAM 系统正沿着多个不同方向不断发展。目前的研究工作不仅致力于进一步提高系统的精度和鲁棒性，也在持续改善深度学习 SLAM 系统的可扩展性。

一个研究方向是继续将 DUSt3R 等前馈网络扩展到数百幅图像 [1156, 1225]。VGGT [1156] 能够在数秒内重建数百幅图像，并直接预测相机位姿、相机内参、深度、点图和特征轨迹，无需三维优化和后处理。不过，VGGT 仍然能够从进一步利用预测的特征轨迹中获益：通过束调整可以进一步细化相机位姿和内参。因此，当需要获得高精度预测结果时，因子图仍然发挥着重要作用。为了将 VGGT 用于更长的图像序列，VGGT-SLAM [724] 构建了一个 SLAM 框架：该框架使用 VGGT 重建局部子地图，再通过因子图将这些子地图对齐到全局坐标系中。

另一个研究方向是进一步完善因子图与深度学习模型的结合。DROID-SLAM 要求输入时已知相机标定参数，并且在中等程度动态环境中的表现不佳；与之不同，MegaSAM [660] 和 Video Pose Engine（ViPE）[489] 能够在高度动态的环境中运行，也不要求已知相机标定参数，而是在推理过程中联合优化相机标定参数。这些方法利用最新的深度估计和语义分割模型，并依靠因子图融合来自多个模型的预测结果。

近期 SLAM 和三维重建模型的一个趋势，是构建在预训练视觉 Transformer 之上。通过自监督学习技术训练得到的视觉基础模型 [1177, 831]（另见第17章），已被证明能够为下游三维重建任务提供出色的初始化。随着预训练方法不断改进，这些改进也有望转化为下游三维任务性能的提升。

这些发展的最终成果，正在推动系统逐步具备无缝处理包含动态物体、纯旋转以及未知相机标定参数等复杂视频的能力。近期基于深度学习的方法已表现出足够的鲁棒性，能够大规模重建互联网视频，例如10万段 YouTube 视频 [489, 931]。

## 13章所涉及的参考文献  

[91] Bloesch, Michael, Czarnowski, Jan, Clark, Ronald, Leutenegger, Stefan, and Davison, Andrew J. 2018a. CodeSLAM—learning a compact, optimisable representation for dense visual SLAM. Pages 2560–2568 of: IEEE Conf. on Computer Vision and Pattern Recognition (CVPR).  
题目翻译：CodeSLAM——用于稠密视觉SLAM的紧凑、可优化表示学习。

[135] Cabon, Yohann, Stoffl, Lucas, Antsfeld, Leonid, Csurka, Gabriela, Chidlovskii, Boris, Revaud, Jérôme, and Leroy, Vincent. 2025. MUSt3R: Multi-view Network for Stereo 3D Reconstruction.  
题目翻译：MUSt3R：用于立体三维重建的多视图网络。

[214] Choy, Christopher B., Gwak, JunYoung, Savarese, Silvio, and Chandraker, Manmohan. 2016. Universal correspondence network. Advances in Neural Information Processing Systems, 29.  
题目翻译：通用对应关系网络。

[217] Chung, Junyoung, Gulcehre, Caglar, Cho, KyungHyun, and Bengio, Yoshua. 2014. Empirical evaluation of gated recurrent neural networks on sequence modeling. arXiv preprint.  
题目翻译：门控循环神经网络在序列建模中的实证评估。

[221] Cipolla, Roberto, Gal, Yarin, and Kendall, Alex. 2018. Multi-task Learning Using Uncertainty to Weigh Losses for Scene Geometry and Semantics. Pages 7482–7491 of: IEEE Conf. on Computer Vision and Pattern Recognition (CVPR).  
题目翻译：利用不确定性对场景几何与语义任务的损失进行加权的多任务学习。

[267] DeTone, Daniel, Malisiewicz, Tomasz, and Rabinovich, Andrew. 2018. Superpoint: Self-supervised interest point detection and description. Pages 224–236 of: IEEE/CVF Conf. on Computer Vision and Pattern Recognition Workshops.  
题目翻译：SuperPoint：自监督兴趣点检测与描述。

[278] Dosovitskiy, Alexey, Fischer, Philipp, Ilg, Eddy, Hausser, Philip, Hazirbas, Caner, Golkov, Vladimir, Van Der Smagt, Patrick, Cremers, Daniel, and Brox, Thomas. 2015. Flownet: Learning optical flow with convolutional networks. Pages 2758–2766 of: Intl. Conf. on Computer Vision (ICCV).  
题目翻译：FlowNet：利用卷积神经网络学习光流。

[280] Dosovitskiy, Alexey, Beyer, Lucas, Kolesnikov, Alexander, Weissenborn, Dirk, Zhai, Xiaohua, Unterthiner, Thomas, Dehghani, Mostafa, Minderer, Matthias, Heigold, Georg, Gelly, Sylvain, Uszkoreit, Jakob, and Houlsby, Neil. 2021. An Image is Worth 16x16 Words: Transformers for Image Recognition at Scale. Intl. Conf. on Learning Representations (ICLR).  
题目翻译：一张图像相当于16×16个词：面向大规模图像识别的Transformer。

[289] Duisterhof, Bardienus, Zust, Lojze, Weinzaepfel, Philippe, Leroy, Vincent, Cabon, Yohann, and Revaud, Jérôme. 2025. MASt3R-SfM: a Fully-Integrated Solution for Unconstrained Structure-from-Motion. Intl. Conf. on 3D Vision (3DV).  
题目翻译：MASt3R-SfM：一种面向无约束运动恢复结构的完整集成方案。

[295] Dusmanu, Mihai, Rocco, Ignacio, Pajdla, Tomáš, Pollefeys, Marc, Sivic, Josef, Torii, Akihiko, and Sattler, Torsten. 2019. D2-Net: A Trainable CNN for Joint Description and Detection of Local Features. Pages 8092–8101 of: IEEE Conf. on Computer Vision and Pattern Recognition (CVPR).  
题目翻译：D2-Net：一种用于局部特征联合描述与检测的可训练卷积神经网络。

[302] Eigen, David, Puhrsch, Christian, and Fergus, Rob. 2014. Depth map prediction from a single image using a multi-scale deep network. Pages 2366–2374 of: Conf. Neural Information Processing Systems (NIPS).  
题目翻译：使用多尺度深度网络从单幅图像预测深度图。

[308] Engel, Jakob, Koltun, Vladlen, and Cremers, Daniel. 2017. Direct sparse odometry. IEEE Trans. Pattern Anal. Machine Intell., 40(3), 611–625.  
题目翻译：直接稀疏里程计。

[328] Fischler, Martin A., and Bolles, Robert C. 1981. Random sample consensus: a paradigm for model fitting with applications to image analysis and automated cartography. Communications of the ACM, 24(6), 381–395.  
题目翻译：随机抽样一致性：一种模型拟合范式及其在图像分析与自动制图中的应用。

[387] Godard, Clément, Mac Aodha, Oisin, and Brostow, Gabriel J. 2016. Unsupervised monocular depth estimation with left-right consistency. arXiv preprint.  
题目翻译：基于左右一致性的无监督单目深度估计。

[388] Golkov, Vladimir, Skwark, Marcin J., Golkov, Antonij, Dosovitskiy, Alexey, Brox, Thomas, Meiler, Jens, and Cremers, Daniel. 2016. Protein contact prediction from amino acid co-evolution using convolutional networks for graph-valued images. Advances in Neural Information Processing Systems (NIPS), 29.  
题目翻译：利用面向图值图像的卷积网络，根据氨基酸协同进化预测蛋白质接触。

[437] Hartley, Richard, and Zisserman, Andrew. 2003. Multiple view geometry in computer vision. Cambridge University Press.  
题目翻译：计算机视觉中的多视图几何。

[447] Hendrycks, Dan, and Gimpel, Kevin. 2016. Bridging Nonlinearities and Stochastic Regularizers with Gaussian Error Linear Units. arXiv preprint.  
题目翻译：利用高斯误差线性单元连接非线性激活与随机正则化方法。

[480] Hu, Mu, Yin, Wei, Zhang, Chi, Cai, Zhipeng, Long, Xiaoxiao, Chen, Hao, Wang, Kaixuan, Yu, Gang, Shen, Chunhua, and Shen, Shaojie. 2024. Metric3d v2: A versatile monocular geometric foundation model for zero-shot metric depth and surface normal estimation. IEEE Trans. Pattern Anal. Machine Intell.  
题目翻译：Metric3D v2：用于零样本度量深度与表面法向估计的通用单目几何基础模型。

[489] Huang, Jiahui, Zhou, Qunjie, Rabeti, Hesam, Korovko, Aleksandr, Ling, Huan, Ren, Xuanchi, Shen, Tianchang, Gao, Jun, Slepichev, Dmitry, Lin, Chen-Hsuan, et al. 2025. ViPE: Video Pose Engine for 3D Geometric Perception. arXiv preprint, arXiv:2508.10934.  
题目翻译：ViPE：用于三维几何感知的视频位姿引擎。

[494] Huang, Zhaoyang, Shi, Xiaoyu, Zhang, Chao, Wang, Qiang, Cheung, Ka Chun, Qin, Hongwei, Dai, Jifeng, and Li, Hongsheng. 2022d. Flowformer: A transformer architecture for optical flow. Pages 668–685 of: European Conf. on Computer Vision (ECCV). Springer.  
题目翻译：FlowFormer：一种用于光流估计的Transformer架构。

[502] Ilg, Eddy, Mayer, Nikolaus, Saikia, Tonmoy, Keuper, Margret, Dosovitskiy, Alexey, and Brox, Thomas. 2017. Flownet 2.0: Evolution of optical flow estimation with deep networks. Pages 2462–2470 of: IEEE Conf. on Computer Vision and Pattern Recognition (CVPR).  
题目翻译：FlowNet 2.0：基于深度网络的光流估计方法的演进。

[514] Jeon, Jinwoo, Lim, Hyunjun, Seo, Dong-Uk, and Myung, Hyun. 2022. Struct-MDC: Mesh-refined unsupervised depth completion leveraging structural regularities from visual SLAM. IEEE Robotics and Automation Letters, 7(3), 6391–6398.  
题目翻译：Struct-MDC：利用视觉SLAM中的结构规律进行网格细化的无监督深度补全。

[528] Jumper, John, Evans, Richard, Pritzel, Alexander, Green, Tim, Figurnov, Michael, Ronneberger, Olaf, Tunyasuvunakool, Kathryn, Bates, Russ, Žídek, Augustin, Potapenko, Anna, et al. 2021. Highly accurate protein structure prediction with AlphaFold. Nature, 596(7873), 583–589.  
题目翻译：利用AlphaFold实现高精度蛋白质结构预测。

[608] Krizhevsky, Alex, Sutskever, Ilya, and Hinton, Geoffrey E. 2012. Imagenet classification with deep convolutional neural networks. Conf. Neural Information Processing Systems (NIPS), 25.  
题目翻译：使用深度卷积神经网络进行ImageNet图像分类。

[640] Lepetit, Vincent, Moreno-Noguer, Francesc, and Fua, Pascal. 2009. Epnp: An accurate o (n) solution to the pnp problem. Intl. J. of Computer Vision, 81(2), 155.  
题目翻译：EPnP：一种精确的O(n)复杂度PnP问题求解方法。

[642] Leroy, Vincent, Cabon, Yohann, and Revaud, Jérôme. 2024. Grounding image matching in 3d with mast3r. Pages 71–91 of: European Conf. on Computer Vision (ECCV). Springer.  
题目翻译：利用MASt3R在三维空间中建立图像匹配的几何基础。

[660] Li, Zhengqi, Tucker, Richard, Cole, Forrester, Wang, Qianqian, Jin, Linyi, Ye, Vickie, Kanazawa, Angjoo, Holynski, Aleksander, and Snavely, Noah. 2024c. Megasam: Accurate, fast, and robust structure and motion from casual dynamic videos. arXiv preprint.  
题目翻译：MegaSAM：从日常动态视频中准确、快速且鲁棒地恢复结构与运动。

[671] Lindenberger, Philipp, Sarlin, Paul-Edouard, and Pollefeys, Marc. 2023. Lightglue: Local feature matching at light speed. Pages 17627–17638 of: IEEE Conf. on Computer Vision and Pattern Recognition (CVPR).  
题目翻译：LightGlue：极速局部特征匹配。

[672] Lipson, Lahav, Teed, Zachary, and Deng, Jia. 2024. Deep patch visual slam. Pages 424–440 of: European Conf. on Computer Vision (ECCV). Springer.  
题目翻译：深度块视觉SLAM。

[690] Long, Jonathan, Shelhamer, Evan, and Darrell, Trevor. 2015. Fully convolutional networks for semantic segmentation. Pages 3431–3440 of: IEEE Conf. on Computer Vision and Pattern Recognition (CVPR).  
题目翻译：用于语义分割的全卷积网络。

[708] Luo, Bin, and Hancock, Edwin R. 1999. Procrustes Alignment with the EM Algorithm. Computer Analysis of Images and Patterns (CAIP).  
题目翻译：使用EM算法进行Procrustes对齐。

[724] Maggio, Dominic, Lim, Hyungtae, and Carlone, Luca. 2025. VGGT-SLAM: Dense RGB SLAM Optimized on the SL(4) Manifold. arXiv preprint, arXiv:2505.12549.  
题目翻译：VGGT-SLAM：在SL(4)流形上优化的稠密RGB SLAM。

[743] Mayer, Nikolaus, Ilg, Eddy, Hausser, Philip, Fischer, Philipp, Cremers, Daniel, Dosovitskiy, Alexey, and Brox, Thomas. 2016. A large dataset to train convolutional networks for disparity, optical flow, and scene flow estimation. Pages 4040–4048 of: IEEE Conf. on Computer Vision and Pattern Recognition (CVPR).  
题目翻译：用于训练卷积网络进行视差、光流和场景流估计的大规模数据集。

[757] Menze, Moritz, Heipke, Christian, and Geiger, Andreas. 2018. Object Scene Flow. ISPRS Journal of Photogrammetry and Remote Sensing (JPRS).  
题目翻译：物体场景流。

[760] Messikommer, Nico, Fang, Carter, Gehrig, Mathias, and Scaramuzza, Davide. 2023. Data-driven feature tracking for event cameras. Pages 5642–5651 of: IEEE Conf. on Computer Vision and Pattern Recognition (CVPR).  
题目翻译：面向事件相机的数据驱动特征跟踪。

[789] Murai, Riku, Dexheimer, Eric, and Davison, Andrew J. 2025. MASt3R-SLAM: Real-Time Dense SLAM with 3D Reconstruction Priors. IEEE Conf. on Computer Vision and Pattern Recognition (CVPR).  
题目翻译：MASt3R-SLAM：利用三维重建先验的实时稠密SLAM。

[831] Oquab, Maxime, Darcet, Timothée, Moutakanni, Théo, Vo, Huy V., Szafraniec, Marc, et al. 2024. DINOv2: Learning Robust Visual Features without Supervision. Trans. on Machine Learning Research (TMLR).  
题目翻译：DINOv2：无监督学习鲁棒视觉特征。

[864] Peng, Xiongfeng, Liu, Zhihua, Li, Weiming, Tan, Ping, Cho, SoonYong, and Wang, Qiang. 2023c. DVI-SLAM: A dual visual inertial SLAM network. arXiv preprint.  
题目翻译：DVI-SLAM：一种双视觉惯性SLAM网络。

[878] Plastria, Frank. 2011. The Weiszfeld Algorithm: Proof, Amendments, and Extensions. Springer US, pp. 357–389.  
题目翻译：Weiszfeld算法：证明、修正与扩展。

[907] Ranjan, Anurag, and Black, Michael J. 2017. Optical flow estimation using a spatial pyramid network. Pages 4161–4170 of: IEEE Conf. on Computer Vision and Pattern Recognition (CVPR).  
题目翻译：使用空间金字塔网络进行光流估计。

[971] Sarlin, Paul-Edouard, DeTone, Daniel, Malisiewicz, Tomasz, and Rabinovich, Andrew. 2020. Superglue: Learning feature matching with graph neural networks. Pages 4938–4947 of: IEEE Conf. on Computer Vision and Pattern Recognition (CVPR).  
题目翻译：SuperGlue：利用图神经网络学习特征匹配。

[990] Sethi, Ishwar K., and Jain, Ramesh C. 1987. Finding Trajectories of Feature Points in a Monocular Image Sequence. IEEE Trans. Pattern Anal. Machine Intell., 9(1), 56–73.  
题目翻译：在单目图像序列中寻找特征点轨迹。

[997] Shan, Qi, Curless, Brian, Furukawa, Yasutaka, Hernandez, Carlos, and Seitz, Steven M. 2014. Occluding contours for multi-view stereo. Pages 4002–4009 of: IEEE Conf. on Computer Vision and Pattern Recognition (CVPR).  
题目翻译：用于多视图立体重建的遮挡轮廓。

[1045] Sturm, Jürgen, Engelhard, Nikolas, Endres, Felix, Burgard, Wolfram, and Cremers, Daniel. 2012. A benchmark for the evaluation of RGB-D SLAM systems. Pages 573–580 of: IEEE/RSJ Intl. Conf. on Intelligent Robots and Systems (IROS). IEEE.  
题目翻译：RGB-D SLAM系统评测基准。

[1051] Sun, Deqing, Yang, Xiaodong, Liu, Ming-Yu, and Kautz, Jan. 2018. Pwc-net: Cnns for optical flow using pyramid, warping, and cost volume. Pages 8934–8943 of: IEEE Conf. on Computer Vision and Pattern Recognition (CVPR).  
题目翻译：PWC-Net：利用金字塔、图像变形和代价体进行光流估计的卷积神经网络。

[1052] Sun, Jiaming, Shen, Zehong, Wang, Yuang, Bao, Hujun, and Zhou, Xiaowei. 2021a. LoFTR: Detector-free local feature matching with transformers. Pages 8922–8931 of: IEEE Conf. on Computer Vision and Pattern Recognition (CVPR).  
题目翻译：LoFTR：基于Transformer的无检测器局部特征匹配。

[1068] Tang, Chengzhou, and Tan, Ping. 2019. Ba-net: Dense bundle adjustment network. Intl. Conf. on Learning Representations (ICLR).  
题目翻译：BA-Net：稠密束调整网络。

[1080] Teed, Zachary, and Deng, Jia. 2018. Deepv2d: Video to depth with differentiable structure from motion. arXiv preprint.  
题目翻译：DeepV2D：利用可微分运动恢复结构将视频转换为深度。

[1081] Teed, Zachary, and Deng, Jia. 2020. RAFT: Recurrent All-Pairs Field Transforms for Optical Flow. arXiv preprint, abs/2003.12039.  
题目翻译：RAFT：用于光流估计的循环全对场变换。

[1082] Teed, Zachary, and Deng, Jia. 2021a. Droid-slam: Deep visual slam for monocular, stereo, and rgb-d cameras. Advances in Neural Information Processing Systems (NIPS), 34, 16558–16569.  
题目翻译：DROID-SLAM：适用于单目、双目和RGB-D相机的深度视觉SLAM。

[1084] Teed, Zachary, Lipson, Lahav, and Deng, Jia. 2023. Deep patch visual odometry. Advances in Neural Information Processing Systems (NIPS), 36, 39033–39051.  
题目翻译：深度块视觉里程计。

[1114] Ummenhofer, Benjamin, Zhou, Huizhong, Uhrig, Jonas, Mayer, Nikolaus, Ilg, Eddy, Dosovitskiy, Alexey, and Brox, Thomas. 2017. Demon: Depth and motion network for learning monocular stereo. Pages 5038–5047 of: IEEE Conf. on Computer Vision and Pattern Recognition (CVPR).  
题目翻译：DeMoN：用于学习单目立体视觉的深度与运动网络。

[1120] van den Oord, Aaron, Li, Yazhe, and Vinyals, Oriol. 2018. Representation Learning with Contrastive Predictive Coding. arXiv preprint.  
题目翻译：利用对比预测编码进行表示学习。

[1129] Vijayanarasimhan, Sudheendra, Ricco, Susanna, Schmid, Cordelia, Sukthankar, Rahul, and Fragkiadaki, Katerina. 2017. Sfm-net: Learning of structure and motion from video. arXiv preprint.  
题目翻译：SfM-Net：从视频中学习结构与运动。

[1137] Von Stumberg, Lukas, Wenzel, Patrick, Khan, Qadeer, and Cremers, Daniel. 2020a. Gn-net: The gauss-newton loss for multi-weather relocalization. IEEE Robotics and Automation Letters, 5(2), 890–897.  
题目翻译：GN-Net：用于多天气条件重定位的高斯–牛顿损失。

[1138] Von Stumberg, Lukas, Wenzel, Patrick, Yang, Nan, and Cremers, Daniel. 2020b. Lm-reloc: Levenberg-marquardt based direct visual relocalization. Pages 968–977 of: Intl. Conf. on 3D Vision (3DV). IEEE.  
题目翻译：LM-Reloc：基于Levenberg–Marquardt方法的直接视觉重定位。

[1155] Wang, Jianyuan, Karaev, Nikita, Rupprecht, Christian, and Novotny, David. 2024a. Vggsfm: Visual geometry grounded deep structure from motion. Pages 21686–21697 of: Proceedings of the IEEE/CVF conference on computer vision and pattern recognition.  
题目翻译：VGGSfM：以视觉几何为基础的深度学习运动恢复结构。

[1156] Wang, Jianyuan, Chen, Minghao, Karaev, Nikita, Vedaldi, Andrea, Rupprecht, Christian, and Novotny, David. 2025b. VGGT: Visual Geometry Grounded Transformer. In: Proceedings of the IEEE/CVF Conference on Computer Vision and Pattern Recognition.  
题目翻译：VGGT：视觉几何基础Transformer。

[1162] Wang, Ruicheng, Xu, Sicheng, Dai, Cassie, Xiang, Jianfeng, Deng, Yu, Tong, Xin, and Yang, Jiaolong. 2025c. Moge: Unlocking accurate monocular geometry estimation for open-domain images with optimal training supervision. IEEE Conf. on Computer Vision and Pattern Recognition (CVPR).  
题目翻译：MoGe：通过优化训练监督实现开放域图像的精确单目几何估计。

[1163] Wang, Sen, Clark, Ronald, Wen, Hongkai, and Trigoni, Niki. 2017b. Deepvo: Towards end-to-end visual odometry with deep recurrent convolutional neural networks. Pages 2043–2050 of: IEEE Intl. Conf. on Robotics and Automation (ICRA). IEEE.  
题目翻译：DeepVO：基于深度循环卷积神经网络的端到端视觉里程计。

[1164] Wang, Shuzhe, Leroy, Vincent, Cabon, Yohann, Chidlovskii, Boris, and Revaud, Jerome. 2024b. Dust3r: Geometric 3d vision made easy. Pages 20697–20709 of: IEEE Conf. on Computer Vision and Pattern Recognition (CVPR).  
题目翻译：DUSt3R：让三维几何视觉变得简单。

[1166] Wang, Wenshan, Zhu, Delong, Wang, Xiangwei, Hu, Yaoyu, Qiu, Yuheng, Wang, Chen, Hu, Yafei, Kapoor, Ashish, and Scherer, Sebastian. 2020c. TartanAir: A dataset to push the limits of visual slam. Pages 4909–4916 of: 2020 IEEE/RSJ International Conference on Intelligent Robots and Systems (IROS). IEEE.  
题目翻译：TartanAir：一个旨在突破视觉SLAM性能极限的数据集。

[1167] Wang, Wenshan, Hu, Yaoyu, and Scherer, Sebastian. 2021c. Tartanvo: A generalizable learning-based vo. Pages 1761–1772 of: Conf. on Robot Learning (CoRL). PMLR.  
题目翻译：TartanVO：一种具有泛化能力的学习式视觉里程计。

[1177] Weinzaepfel, Philippe, Leroy, Vincent, Lucas, Thomas, Brégier, Romain, Cabon, Yohann, Arora, Vaibhav, Antsfeld, Leonid, Chidlovskii, Boris, Csurka, Gabriela, and Revaud, Jérôme. 2022. Croco: Self-supervised pre-training for 3d vision tasks by cross-view completion. Pages 3502–3516 of: Conf. Neural Information Processing Systems (NIPS), vol. 35.  
题目翻译：CroCo：通过跨视图补全进行三维视觉任务的自监督预训练。

[1187] Wimbauer, Felix, Yang, Nan, Von Stumberg, Lukas, Zeller, Niclas, and Cremers, Daniel. 2021. Monorec: Semi-supervised dense reconstruction in dynamic environments from a single moving camera. Pages 6112–6122 of: IEEE Conf. on Computer Vision and Pattern Recognition (CVPR).  
题目翻译：MonoRec：利用单台运动相机在动态环境中进行半监督稠密重建。

[1188] Wimbauer, Felix, Yang, Nan, Rupprecht, Christian, and Cremers, Daniel. 2023. Behind the scenes: Density fields for single view reconstruction. Pages 9076–9086 of: IEEE Conf. on Computer Vision and Pattern Recognition (CVPR).  
题目翻译：幕后场景：用于单视图重建的密度场。

[1193] Wu, Hao, Sankaranarayanan, Aswin C., and Chellappa, Rama. 2007. In Situ Evaluation of Tracking Algorithms Using Time Reversed Chains. In: IEEE Conf. on Computer Vision and Pattern Recognition (CVPR).  
题目翻译：利用时间反向链对跟踪算法进行现场评估。

[1225] Yang, Jianing, Sax, Alexander, Liang, Kevin J., Henaff, Mikael, Tang, Hao, Cao, Ang, Chai, Joyce, Meier, Franziska, and Feiszli, Matt. 2025. Fast3r: Towards 3d reconstruction of 1000+ images in one forward pass. Pages 21924–21935 of: Proceedings of the Computer Vision and Pattern Recognition Conference.  
题目翻译：Fast3R：朝着单次前向传播实现1000余幅图像的三维重建迈进。

[1228] Yang, Nan, Wang, Rui, Stuckler, Jorg, and Cremers, Daniel. 2018b. Deep virtual stereo odometry: Leveraging deep depth prediction for monocular direct sparse odometry. Pages 817–833 of: European Conf. on Computer Vision (ECCV).  
题目翻译：深度虚拟双目里程计：利用深度预测增强单目直接稀疏里程计。

[1229] Yang, Nan, Stumberg, Lukas von, Wang, Rui, and Cremers, Daniel. 2020c. D3vo: Deep depth, deep pose and deep uncertainty for monocular visual odometry. Pages 1281–1292 of: IEEE Conf. on Computer Vision and Pattern Recognition (CVPR).  
题目翻译：D3VO：面向单目视觉里程计的深度估计、位姿估计与不确定性估计。

[1284] Zhang, Zichao, Sattler, Torsten, and Scaramuzza, Davide. 2021b. Reference Pose Generation for Long-term Visual Localization via Learned Features and View Synthesis. Intl. J. of Computer Vision, 129(4), 821–844.  
题目翻译：通过学习特征与视图合成生成用于长期视觉定位的参考位姿。

[1296] Zhou, Qian-Yi, and Koltun, Vladlen. 2013. Dense scene reconstruction with points of interest. ACM Trans. on Graphics (TOG), 32(4).  
题目翻译：利用兴趣点进行稠密场景重建。

[1299] Zhou, Tinghui, Brown, Matthew, Snavely, Noah, and Lowe, David G. 2017. Unsupervised learning of depth and ego-motion from video. Pages 1851–1858 of: IEEE Conf. on Computer Vision and Pattern Recognition (CVPR).  
题目翻译：从视频中无监督学习深度与自运动。
