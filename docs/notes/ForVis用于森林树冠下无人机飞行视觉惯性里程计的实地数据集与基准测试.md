# 一个无人机森林场景数据集ForVis及七个视觉惯性SLAM的测评  

ForVis(Forest Vision)是一个面向森林环境下无人机飞行场景的数据集，主要是双目+IMU数据，无激光雷达，包含开阔草地、林间(树冠下方)和森林上方三类环境，同时其论文对ORB-SLAM3、Basalt-VIO、stella vslam、OpenVINS、SVO Pro、OKVIS2-X 和 Kimera-VIO在此数据集上进行了测评，从测得的结果来看SVO Pro整体上最优，具体详见论文，还对比了D435i 与 OAK-D Pro W两个相机的效果，明显大视场角要好些。数据集采用EuRoC格式组织，也可以转为bag包的来使用。        

数据集网盘地址： https://drive.google.com/drive/folders/1T3nJRqQwyy-msXUD_-oBVeV6XnQXUZ76?usp=drive_link  
![输入图片说明](picture/202610281321.png)  

ForVis的论文全文并不长，有兴趣的可以读读，下面放上论文的全文翻译。      

# ForVis：用于森林树冠下无人机飞行视觉惯性里程计的实地数据集与基准测试

**原文标题：** *ForVis: An In-Field Dataset and Benchmark for VIO Using Under-Canopy UAV Flights in Forests*  
**作者：** Arman Kiani¹、Masoud Ataei¹、Elvis Gyaase¹、Jeffrey Eiyike¹、Aaron Weiskittel²、Prabuddha Chakraborty¹、Vikas Dhiman¹  
**作者单位：** ¹ 美国缅因大学电气与计算机工程系；² 美国缅因大学林业资源学院  
**论文地址：** https://arxiv.org/abs/2609.35482 ，2026 年 9 月 28 日  


## 摘要

无人机上的视觉惯性SLAM（Visual-Inertial SLAM，VI-SLAM）在真实森林环境中的性能仍难以得到充分评估，因为运动、光照变化、重复性植被纹理以及振动等因素都会影响其状态估计。

本文提出 ForVis，这是一个面向森林环境下无人机飞行场景的实地数据集与评测基准，旨在评估 VI-SLAM 系统的性能。该数据集包含 12 段飞行序列，覆盖开阔草地、林冠上方和林冠下方三类环境。数据采集过程中，搭载的 Intel RealSense D435i 和 OAK-D Pro Wide 两套相机系统用于记录视觉数据，同时采集惯性测量数据和飞控数据。整个数据集累计包含 563.8 秒的飞行记录，对应的飞行轨迹总长为 1096.8 米。

本文对 7 种开源 VI-SLAM 系统进行了基准测试，共完成 504 次运行。实验结果表明，与不同算法之间的性能差异相比，传感器的选择对轨迹误差的影响更为显著：对于全部 7 种方法，使用 OAK-D Pro Wide 相机时得到的轨迹误差中位数均低于使用 D435i 时的结果。

ForVis 旨在为复杂森林飞行环境下 VI-SLAM 系统的运行速度、定位精度和鲁棒性评估提供支持，推动相关算法在真实环境中的性能验证与改进。

**ForVis 数据集下载：** <https://drive.google.com/drive/folders/1T3nJRqQwyy-msXUD_-oBVeV6XnQXUZ76?usp=drive_link>

## I. 引言

树冠下方的森林环境复杂、缺乏规则结构，而且往往存在全球导航卫星系统（GNSS）信号退化的问题。无人驾驶飞行器（UAV）必须在树木、树枝、茂密植被、不平坦地形以及快速变化的光照环境中飞行。在树冠下方作业能够支持一些仅从树冠上方进行感知难以充分完成的任务，例如详细的森林清查、近距离检查、搜救、环境监测和自主探索。

过去，许多在复杂户外环境和森林中运行的自主无人机，主要依赖激光雷达（LiDAR）进行定位、建图和障碍物感知 [16]。LiDAR 能直接测量几何信息，而且相对不易受光照变化影响，因此特别适合包含树木及其他几何结构的环境。例如，Liu 等人 [12] 展示了在茂密森林树冠下的大范围自主飞行，使用语义定位与建图（Semantic Localization and Mapping，SLAM）：从 LiDAR 测量数据中提取树干和地面平面，以此约束无人机位姿，并构建森林的语义表征。

尽管具有这些优势，LiDAR 比相机甚至深度相机更重、功耗更高、成本也更高，因此不适合载荷能力和续航时间有限的小型无人机平台。因此，研究人员越来越关注主要依靠视觉与惯性传感器，使无人机能够在复杂户外环境中自主飞行。比如，Laina 等人 [11] 最近展示了在非结构化且障碍密集的户外环境中，使用轻量级被动视觉与惯性传感器、而不依赖 LiDAR，实现大范围自主无人机导航。这些进展有力地说明，视觉惯性感知有望使自主飞行平台变得更小、更易于普及。

然而，真实环境中的树冠下飞行会面临光照变化、重复的视觉纹理、摆动的树叶、运动模糊、振动、丢帧、剧烈旋转，以及螺旋桨下洗气流扰动植被等问题。在这些条件下，ORB-SLAM3 [4]、Basalt-VIO [23]、stella vslam [21]、OpenVINS [9]、OKVIS2-X [2] 和 Kimera-VIO [18] 等视觉惯性 SLAM 算法的鲁棒性仍缺乏充分测试。

为了评估和比较现有 VI-SLAM 算法在树冠下飞行中的速度、精度和鲁棒性，需要相应的评估数据集与基准测试。目前已有若干标准 VI-SLAM 数据集，例如 EuRoC [3]、TUM-VI [20] 和 KITTI [8]，但它们采集于室内或城市环境，无法体现森林环境的挑战。针对森林的数据集（例如 FinnForest [1]）主要面向地面车辆视角下的 VI-SLAM。此外，Wild-Places [10] 和 Oxford Forest 数据集 [15] 主要关注利用手持或背负式平台采集数据进行基于 LiDAR 的地点识别。然而，现有数据集均未采集真实森林中的树冠下无人机飞行数据。

为解决这一需求，本文提出 **Forest Vision（ForVis）数据集**，这是一个专为 VI-SLAM 算法基准测试设计的树冠下无人机数据集，如图 1 所示。数据集的主要组成部分包括：

1. 真实树冠下无人机飞行期间，由两套机载相机系统采集并同步的视觉与惯性数据，以及 PX4 ULog 飞控日志；
2. 对于在开阔区域采集的轨迹，提供 RTK 固定解 GNSS 定位数据；
3. 根据环境不同，采用不同的参考策略评估 VI-SLAM 轨迹：在开阔区域使用 RTK 固定解作为真值参考；在森林树冠下，由于无法获得可靠的 RTK 定位，则使用闭环约束评估轨迹一致性。

![输入图片说明](picture/202610281201.png)   
图 1 说明：ForVis 数据集、传感器与轨迹可视化  
- **(a) 飞行平台：** 平台参考 ARK-RIG5 设计，在一架 5 英寸四旋翼无人机上，将 OAK-D Pro W 安装在 RealSense D435i 下方，并在上方安装 ARK X20 RTK GNSS 接收机作为真值参考。
- **(b) OAK-D Pro 具有更宽的视场：** 展示两种传感器在草地、树冠上方和树冠下方三种环境中的相同场景，并标注每帧 FAST 角点数的中位数。对两种传感器而言，森林内部是数据集中视觉特征最丰富的环境，而树冠顶部的特征最少。
- **(c) 七种 VI-SLAM 方法的轨迹可视化：** 展示各方法在 `mdw_1` 序列中的结果，并与 RTK 参考轨迹（黑色）对齐。所有方法在 D435i 上的表现都逊于 OAK-D Pro。图中报告的中位 ATE 分别约为 OAK-D 0.41 m 和 D435i 0.55 m；另有一条发散轨迹未显示。

## II. ForVis 数据集

ForVis 数据集包含 12 段飞行序列，覆盖开阔草地（`mdw_*`）、树冠上方（`abv_*`）和树冠下方（`can_*`）三类环境。数据总计包含 **563.8 秒飞行、1096.8 米空中轨迹、105,811 对立体图像，以及 28.1 GB 数据**。

表 I 总结了这 12 段基准测试序列。表中的 roll 和 pitch 列表示整个序列内姿态变化的总量；yaw 表示累计航向变化；角速度模长p99 表示机体系角速度模长的第 99 百分位数，相比最大角速度，这一指标对个别尖峰不那么敏感。表中还列出了序列持续时间、路径长度、高度范围、最大速度、记录的立体图像对数、帧保存率、数据集大小以及起点闭合误差。

这里的起点闭合误差，是指 VI-SLAM 算法估计的起点到终点位移与参考位移之间的差值。对于树冠下序列，参考位移来自人工测量；对于其他序列，则由实时动态（RTK）GNSS 测量。

RTK GNSS 使用固定参考站提供的改正数据来降低定位误差，从而实现厘米级定位。对于草地和树冠上方的 6 段序列，数据集提供 RTK 固定解真值，其报告的水平噪声约为 2 cm，其中 `abv_3` 序列为 8 cm。树冠下无法持续保持可靠的 RTK 固定解，报告的 GNSS 噪声上升至 1.64–2.78 m。另一项参考指标是返航起点闭合误差，为 12–35 cm，反映系统返航后估计位置与初始起飞位置之间的差异。因此，对于树冠下序列，本文使用返航闭合误差作为精度的代理指标，而不使用 GNSS 作为真值。

### 表 I：12 段基准测试序列

表中包含三类环境，其中 6 段为树冠下序列。Roll/Pitch 为整个飞行过程中的姿态变化总量，Yaw 为累计航向变化。`Frames` 是实际保存图像帧相对于请求帧率的百分比（D435i 为 30 FPS、OAK-D 为 40 FPS），报告两种传感器中帧保存率较低者。对于开阔天空序列，Closure 是 RTK 参考轨迹自身的闭合残差；对于树冠下序列，则是飞行员返回起降垫的位置误差，人工测量（†，±5 cm），因为接收机的漂移可能大于飞行器本身的移动。

| 序列     | Roll/Pitch [°] | Yaw [°] |  时长 [s] |   路径 [m] | 高度范围 [m] | 最大速度 [m/s] |  角速度模长p99 [°/s] |      图像数 | 帧保存率 [%] | 大小 [GB] | 闭合误差 [m] | 真值参考           |
| -------- | -------------: | ------: | --------: | ---------: | -----------: | -------------: | ----------------: | ----------: | -----------: | --------: | -----------: | ------------------ |
| mdw_1    |          31/32 |     151 |      39.7 |       74.0 |          7.0 |           4.72 |                93 |       7,281 |         94.4 |       1.8 |         0.05 | RTK 固定解，2.0 cm |
| mdw_2    |          52/37 |     140 |      34.7 |       70.4 |         13.8 |           7.99 |                81 |       6,159 |         87.3 |       1.5 |         0.10 | RTK 固定解，2.0 cm |
| mdw_3    |          69/70 |     427 |      39.1 |       66.6 |          5.6 |           5.49 |               158 |       7,086 |         91.8 |       1.8 |         0.10 | RTK 固定解，2.0 cm |
| abv_1    |          35/41 |     386 |      54.5 |       93.8 |         10.8 |           4.69 |               117 |       9,837 |         91.8 |       2.0 |         0.02 | RTK 固定解，2.0 cm |
| abv_2    |          54/57 |     464 |      52.6 |      108.4 |         14.1 |           8.64 |                98 |       9,585 |         93.6 |       2.1 |         0.05 | RTK 固定解，2.0 cm |
| abv_3    |          51/60 |     365 |      50.1 |      187.3 |         30.1 |          10.09 |                99 |       9,174 |         91.4 |       2.0 |         0.28 | RTK 固定解，8.0 cm |
| can_1    |          43/43 |     119 |      38.8 |       94.0 |         21.7 |           7.01 |                91 |       7,256 |         93.2 |       2.2 |        0.23† | GNSS 不可用        |
| can_2    |          14/24 |     202 |      42.4 |       58.0 |         10.5 |           3.55 |               134 |       7,660 |         90.8 |       2.1 |        0.32† | GNSS 不可用        |
| can_3    |          34/37 |     154 |      47.0 |       84.0 |         19.3 |           5.75 |               108 |       9,404 |         93.3 |       2.8 |        0.23† | GNSS 不可用        |
| can_4    |          39/56 |     168 |      58.1 |       90.4 |         17.5 |           4.14 |                93 |      10,880 |         94.8 |       3.2 |        0.20† | GNSS 不可用        |
| can_5    |          50/55 |     260 |      54.0 |       81.6 |         16.4 |           6.25 |                99 |      10,084 |         90.8 |       3.1 |        0.12† | GNSS 不可用        |
| can_6    |          56/42 |     326 |      52.7 |       88.3 |         22.2 |           6.23 |               111 |      11,405 |         94.2 |       3.3 |        0.35† | GNSS 不可用        |
| 合计 |                |         | 563.8 | 1096.8 |              |                |                   | 105,811 |              |  28.1 |              |                    |

## III. VI-SLAM 基准测试与数据集分析

本文评估了 7 种开源算法：ORB-SLAM3 [4]、Basalt-VIO [23]、stella vslam [21]、OpenVINS [9]、SVO Pro [7]、OKVIS2-X [2] 和 Kimera-VIO [18]。其中 6 种算法使用视觉惯性信息，Stella-VSLAM 则仅使用双目视觉。

- **ORB-SLAM3 [4]：** 将基于特征的双目惯性跟踪与束调整、稀疏关键帧建图和闭环检测相结合。
- **Basalt-VIO [23]：** 依靠光流跟踪和滑动窗口优化，不进行闭环检测。
- **stella vslam [21]：** 以纯双目模式运行，作为基于特征的 SLAM 基线，使用稀疏建图和闭环检测。本文使用其公开实现：<https://github.com/stella-cv/stella_vslam>。
- **OpenVINS [9]：** 提供了另一种基于滤波器的方法，以多状态约束卡尔曼滤波器（MSCKF）[14] 为基础；在本文实验中，它产生了确定性结果。
- **SVO Pro [7]：** 采用半直接法，将直接图像对齐与特征匹配结合起来；本文以仅 VIO 模式运行，并关闭闭环检测。
- **OKVIS2-X [2]：** 使用滑动窗口因子图，将 IMU 预积分与视觉重投影误差紧密耦合，但实验中表现出较大的重复运行结果波动，并偶尔发生发散。
- **Kimera-VIO [18]：** 同样使用因子图优化，后端采用 GTSAM [5]；本文仅评估其双目惯性里程计组件。

本文在两种传感器上，对全部 12 段序列分别运行 7 种算法，每种算法使用不同随机种子重复运行 3 次，因此总计为 **504 次运行（7 × 3 × 2 × 12）**。表 V 中的“CPU 平均值”和“峰值内存”报告重复运行的均值，而平均平移误差（ATE）和“路径误差”报告中位数。所有实验均在同一台工作站上运行，硬件为 AMD Ryzen 9 9955HX 和 32 GB RAM。每种方法运行在独立的 Docker 容器中，固定使用 8 个物理 CPU 核心（不使用 SMT 逻辑线程），并限制内存为 16 GB。

### A. 基准测试结果

表 II 总结了 7 种方法的精度和计算成本。每段序列的详细基准测试结果见附录表 V。不同类型的序列——草地、树冠上方和树冠下方——产生了不同的评估结果。

在草地序列上，SVO Pro 和 OKVIS2-X 在 OAK-D 上的精度最高，路径误差分别为 0.37% 和 0.38%。SVO Pro 对传感器变化的鲁棒性较好，在 OAK-D 和 D435i 上的路径误差分别为 0.37% 和 0.67%。在树冠上方序列中，SVO Pro 在两种传感器上都取得了最低路径误差，分别为 0.69% 和 0.73%；而其他一些方法误差明显更大，或者未能完成整个序列，尤其是 Stella-VSLAM 和 Kimera-VIO。

在树冠下序列中，各方法的误差普遍增大：OAK-D 上的路径误差范围为 1.88%–3.08%，D435i 上为 1.83%–2.41%。这说明即使对在开阔环境中表现良好的方法而言，树冠下环境依然具有挑战性。在 OAK-D 上，所有方法的树冠下路径误差约为 1.9%–3.1%，高于草地环境；D435i 的路径误差约为 1.8%–2.4%，同时有更多序列未能完整完成。在全部序列中，Basalt 和 OpenVINS 的实时计算因子最低，分别为 0.13 和 0.29。

### 表 II：两种传感器上的精度与计算成本

ATE 为各环境内不同序列结果的中位数；路径误差为 ATE 占重建路径长度的比例。上标 ¹、² 表示参与计算的序列少于 3 段；“—”表示没有序列被完整跟踪。树冠下的结果使用米级精度参考进行评分，因此不能与其他四列开阔天空环境的结果直接比较。计算成本是在严格串行条件下测得的 10 段序列的结果（仅运行一个容器、使用 8 个物理核心，且不运行其他任务）。9 月 4 日新增的两段序列在两个工作进程并行的条件下测量，因此不纳入计算成本统计，但仍纳入精度统计。*SVO Pro 的输入帧率固定为传感器采集帧率，因此其实时因子由设计决定，而非实际测量得到。*

| 传感器          | 方法         | 草地 ATE [m] | 草地路径误差 | 树冠上方 ATE [m] | 树冠上方路径误差 | 树冠下 ATE [m] | 树冠下路径误差 | 平均运行时间 [s] | 实时因子（实际耗时/数据时长） | CPU 平均值 [%] | 峰值内存 [MB] | 完成序列数 |
| --------------- | ------------ | -----------: | -----------: | ---------------: | ---------------: | -------------: | -------------: | ---------------: | ----------------------------: | -------------: | ------------: | ---------: |
| OAK-D Pro W     | ORB-SLAM3    |         0.58 |        0.77% |            3.72² |           2.33%² |           1.75 |          2.25% |             65.0 |                          1.45 |            238 |           774 |      11/12 |
| OAK-D Pro W     | OKVIS2-X     |         0.28 |        0.38% |             1.24 |            0.99% |           1.82 |          2.06% |             65.7 |                          1.43 |            234 |          1016 |      12/12 |
| OAK-D Pro W     | Basalt       |         1.71 |        1.63% |             1.03 |            0.82% |           1.96 |          2.12% |             32.0 |                          0.70 |            725 |           241 |      12/12 |
| OAK-D Pro W     | Stella-VSLAM |         1.10 |        1.52% |             2.54 |            2.10% |           1.88 |          2.15% |            178.5 |                          3.89 |            174 |           811 |      12/12 |
| OAK-D Pro W     | SVO Pro      |         0.62 |        0.37% |             1.31 |            0.69% |           1.82 |          1.88% |             64.6 |                         1.42* |             94 |           354 |      12/12 |
| OAK-D Pro W     | OpenVINS     |         0.38 |        0.49% |             1.54 |            1.47% |           1.88 |          2.17% |             25.5 |                          0.56 |            102 |           363 |      12/12 |
| OAK-D Pro W     | Kimera-VIO   |         0.86 |        1.13% |            8.90² |          11.49%² |           2.32 |          3.08% |            121.9 |                          2.63 |            188 |          7250 |      11/12 |
| RealSense D435i | ORB-SLAM3    |         0.33 |        0.41% |             1.00 |            0.85% |           1.94 |          2.17% |             51.8 |                          1.14 |            144 |           718 |      12/12 |
| RealSense D435i | OKVIS2-X     |         0.42 |        0.53% |             1.25 |            1.01% |           2.07 |          2.21% |             40.0 |                          0.88 |            195 |           529 |      12/12 |
| RealSense D435i | Basalt       |         0.41 |        0.51% |             1.88 |            0.89% |           2.26 |          2.31% |              5.7 |                          0.13 |            786 |           117 |      12/12 |
| RealSense D435i | Stella-VSLAM |         2.85 |        2.89% |            8.66² |          12.97%² |           2.10 |          2.29% |             31.8 |                          0.70 |            195 |           404 |      11/12 |
| RealSense D435i | SVO Pro      |         0.64 |        0.67% |            2.93² |           0.73%² |           2.00 |          1.83% |             64.3 |                         1.42* |             58 |           257 |      11/12 |
| RealSense D435i | OpenVINS     |        0.82² |       0.89%² |            2.67² |           1.79%² |           2.17 |          2.29% |             12.9 |                          0.29 |             83 |           245 |      10/12 |
| RealSense D435i | Kimera-VIO   |         2.01 |        2.30% |           10.50² |          13.24%² |           2.14 |          2.41% |            111.6 |                          2.37 |            155 |          2612 |      11/12 |

### 1）树冠下 VI-SLAM 面临的挑战

在 504 次基准测试运行中，有 472 次产生了可用的轨迹估计。如表 III 所示，两种传感器都出现了失败，但 D435i 上的失败明显更多：D435i 的运行中有 10% 丢失跟踪，而 OAK-D Pro W 为 3%。D435i 的大多数失败由尺度发散导致（18 次）；OAK-D Pro W 仅出现 3 次尺度失败，此外还有少数进程失败和 ATE 评估失败。更详细的分类见附录 A-E。

本文也报告了各算法的计算成本，以便在嵌入式系统上部署时选择算法。实时因子（Real-Time Factor，RTF）小于 1 表示算法在本次基准测试工作站上的处理速度快于实时；RTF 大于 1 则表示处理速度慢于输入数据速率。尽管运行时间的缩放关系依赖硬件，但算法计算成本的相对排序预计也会反映到嵌入式系统上。

结果表明，相比算法选择，传感器配置产生的影响更为一致。在草地和树冠上方序列中，OAK-D Pro W 通常比 D435i 具有更低的轨迹误差和更高的完成率，不过提升幅度因算法而异。此前针对传感器层面的比较也报告了 D435 与 OAK-D Pro 在不同运行条件下存在显著差异 [19]。

两种传感器在多个方面存在差异，这些差异可能影响精度。如表 IV 所示，它们不仅视场和分辨率不同，立体帧率也不同（D435i 为 30 Hz，OAK-D Pro W 为 40 Hz），IMU 采样率也不同。这些差异对 VI-SLAM 很重要，因为更高的更新率能在快速运动时为观测提供更大的时间重叠，从而改善跟踪性能。此外，OAK-D Pro W 更宽的视场和更高的双目帧率也有助于在运动过程中保留更多特征。

### 表 III：两种传感器在全部基准测试运行中的失败统计

“进程失败”表示执行失败；“无 ATE”表示算法生成了轨迹，但无法进行评估；“尺度发散”表示尺度超出可接受范围 0.7–1.5；“轨迹突跳（Excursion）”表示出现较大的瞬时轨迹误差。

| 传感器          | 运行次数 | 可用结果 | 进程失败 | 无 ATE | 尺度发散 | 轨迹突跳 |   失败率 |
| --------------- | -------: | -------: | -------: | -----: | -------: | -------: | -------: |
| OAK-D Pro W     |      252 |      244 |        3 |      1 |        3 |        1 |       3% |
| RealSense D435i |      252 |      228 |        0 |      0 |       18 |        6 |      10% |
| **合计**        |  **504** |  **472** |    **3** |  **1** |   **21** |    **7** | **6.3%** |

### IV. 数据采集平台

ForVis 数据集使用一架定制的 5 英寸四旋翼无人机采集，该无人机专为低空森林飞行设计，并配备 Raspberry Pi 5（RPi5）用于机载感知和数据记录。该平台基于 ARK Electronics 改进的 ARK-RIG5 设计，并在选择时考虑了其对美国《国防授权法案》（NDAA）第 889 条的合规性要求。

两套相机系统通过减振安装座固定，以提供互补的视觉与惯性测量数据。传感器规格与配置见表 IV。安装座在降低机架振动传递的同时，保持传感器与机体坐标系之间的相对变换固定。机载计算机和相机由无人机电源系统通过稳压转换器供电；由于 OAK 相机功耗需求更高，因此 OAK 相机和 RPi5 通过专用转换器供电。有关 GNSS/RTK 参考系统的设置及其在森林树冠下的性能，详见附录 A-B。

### 表 IV：ForVis 数据集使用的传感器规格

| 规格                       |        RealSense D435i |         OAK-D Pro Wide |
| -------------------------- | ---------------------: | ---------------------: |
| 双目红外分辨率             |              848 × 480 |             1280 × 800 |
| 双目红外帧率               |                  30 Hz |                  40 Hz |
| RGB 分辨率                 |              848 × 480 |              640 × 400 |
| RGB 帧率                   |                  30 Hz |                  20 Hz |
| 陀螺仪采样率               |                 200 Hz |                 400 Hz |
| 加速度计采样率             |                 100 Hz |                 400 Hz |
| 视场角（对角线/水平/垂直） |        95° / 87° / 58° |    150° / 127° / 79.5° |
| 向下倾角                   | 约 22°（树冠下约 12°） | 约 33°（树冠下约 25°） |

## V. 结论

本文提出了 ForVis，这是一个面向森林环境中 VI-SLAM 的真实无人机数据集与基准测试。该数据集将两种传感器同步采集的双目和惯性测量数据，与飞控数据结合起来，覆盖草地、树冠上方和树冠下方三类飞行环境。

对 7 种开源系统进行的基准测试表明，算法表现强烈依赖传感器和飞行条件。对于所有受测方法，OAK-D Pro 的轨迹误差低于 D435i，失败次数也更少；两种传感器在视场、分辨率、帧率、双目基线和 IMU 采样率方面存在差异。树冠上方序列最能区分不同算法的性能，而树冠下方序列则对算法构成了最大的挑战。

总之，ForVis 能通过推动研究人员开发更准确、更鲁棒或更快速的算法，促进 VI-SLAM 技术的发展，使其更适合真实世界部署。

## 致谢

本研究得到美国国家科学基金会（National Science Foundation）项目资助，资助编号为 2416915（E-RISE RII）。作者感谢合作伙伴和实验室成员在无人机平台开发过程中提供的支持。

## 参考文献

> 下列条目保留原文的作者、出版信息与可检索的英文题名；方括号内为题名中文译文，便于阅读和检索。

[1] Ihtisham Ali, Ahmed Durmush, Olli Suominen, Jari Yli-Hietanen, Sari Peltonen, Jussi Collin, and Atanas Gotchev. *Finnforest dataset: A forest landscape for visual slam*（FinnForest 数据集：用于视觉 SLAM 的森林景观）. *Robotics and Autonomous Systems*, 132:103610, 2020.

[2] Simon Boche, Jaehyung Jung, Sebastian Barbas Laina, and Stefan Leutenegger. *Okvis2-x: Open keyframe-based visual-inertial slam configurable with dense depth or lidar, and gnss*（OKVIS2-X：可配置稠密深度、LiDAR 和 GNSS 的开放式关键帧视觉惯性 SLAM）. *IEEE Transactions on Robotics*, 2025.

[3] Michael Burri, Janosch Nikolic, Pascal Gohl, Thomas Schneider, Joern Rehder, Sammy Omari, Markus W Achtelik, and Roland Siegwart. *The euroc micro aerial vehicle datasets*（EuRoC 微型飞行器数据集）. *The International Journal of Robotics Research*, 35(10):1157–1163, 2016.

[4] Carlos Campos, Richard Elvira, Juan J. Gómez Rodríguez, José M. M. Montiel, and Juan D. Tardós. *Orb-slam3: An accurate open-source library for visual, visual–inertial, and multimap slam*（ORB-SLAM3：用于视觉、视觉惯性和多地图 SLAM 的高精度开源库）. *IEEE Transactions on Robotics*, 37(6):1874–1890, 2021. DOI: 10.1109/TRO.2021.3075644.

[5] Frank Dellaert. *Factor graphs and gtsam: A hands-on introduction*（因子图与 GTSAM：实践入门）. 2012.

[6] Mehmet Eren, Zümrüt Kurtulgu, and Atınç PIRTI. *Evaluation of the repeatability and accuracy of rtk gnss under tree canopy*（树冠下 RTK GNSS 重复性与精度评估）. *Jurnal Sylva Lestari*, 13(2), 2025.

[7] Christian Forster, Zichao Zhang, Michael Gassner, Manuel Werlberger, and Davide Scaramuzza. *Svo: Semidirect visual odometry for monocular and multicamera systems*（SVO：面向单目与多相机系统的半直接视觉里程计）. *IEEE Transactions on Robotics*, 33(2):249–265, 2016.

[8] Andreas Geiger, Philip Lenz, and Raquel Urtasun. *Are we ready for autonomous driving? the kitti vision benchmark suite*（我们准备好自动驾驶了吗？KITTI 视觉基准套件）. In *2012 IEEE Conference on Computer Vision and Pattern Recognition*, pages 3354–3361. IEEE, 2012.

[9] Patrick Geneva, Kevin Eckenhoff, Woosik Lee, Yulin Yang, and Guoquan Huang. *Openvins: A research platform for visual-inertial estimation*（OpenVINS：视觉惯性状态估计研究平台）. In *2020 IEEE International Conference on Robotics and Automation (ICRA)*, pages 4666–4672. IEEE, 2020.

[10] Joshua Knights, Kavisha Vidanapathirana, Milad Ramezani, Sridha Sridharan, Clinton Fookes, and Peyman Moghadam. *Wild-places: A large-scale dataset for lidar place recognition in unstructured natural environments*（Wild-Places：面向非结构化自然环境中 LiDAR 地点识别的大规模数据集）. In *2023 IEEE International Conference on Robotics and Automation (ICRA)*, pages 11322–11328. IEEE, 2023.

[11] Sebastian Barbas Laina, Simon Boche, Sotiris Papatheodorou, Dimos Tzoumanikas, Simon Schaefer, Hanzhi Chen, and Stefan Leutenegger. *Scalable outdoors autonomous drone flight with visual-inertial slam and dense submaps built without lidar*（无需 LiDAR、使用视觉惯性 SLAM 和稠密子地图构建的可扩展户外无人机自主飞行）. In *2025 IEEE/RSJ International Conference on Intelligent Robots and Systems (IROS)*, pages 5440–5447. IEEE, 2025.

[12] Xu Liu, Guilherme V. Nardari, Fernando Cladera, Yuezhan Tao, Alex Zhou, Thomas Donnelly, Chao Qu, Steven W. Chen, Roseli A. F. Romero, Camillo J. Taylor, et al. *Large-scale autonomous flight with real-time semantic slam under dense forest canopy*（茂密森林树冠下基于实时语义 SLAM 的大规模自主飞行）. *IEEE Robotics and Automation Letters*, 7(2):5512–5519, 2022.

[13] MAVLink. *MAVLink Common Message Set: GPS FIX TYPE*（MAVLink 通用消息集：GPS 定位类型）. <https://mavlink.io/en/messages/common.html>. 访问日期：2026-08-24。

[14] Anastasios I. Mourikis and Stergios I. Roumeliotis. *A multi-state constraint kalman filter for vision-aided inertial navigation*（用于视觉辅助惯性导航的多状态约束卡尔曼滤波器）. In *Proceedings 2007 IEEE International Conference on Robotics and Automation*, pages 3565–3572. IEEE, 2007.

[15] Haedam Oh, Nived Chebrolu, Matias Mattamala, Leonard Freißmuth, and Maurice Fallon. *Evaluation and deployment of lidar-based place recognition in dense forests*（稠密森林中基于 LiDAR 的地点识别评估与部署）. In *2024 IEEE/RSJ International Conference on Intelligent Robots and Systems (IROS)*, pages 12824–12831. IEEE, 2024.

[16] Ankit Prabhu, Xu Liu, Igor Spasojevic, Yuwei Wu, Yifei Shao, Dexter Ong, Jiuzhou Lei, Patrick Corey Green, Pratik Chaudhari, and Vijay Kumar. *Uavs for forestry: Metric-semantic mapping and diameter estimation with autonomous aerial robots*（面向林业的无人机：自主空中机器人进行度量—语义建图与直径估计）. *Mechanical Systems and Signal Processing*, 208:111050, 2024. ISSN 0888-3270. DOI: <https://doi.org/10.1016/j.ymssp.2023.111050>. URL: <https://www.sciencedirect.com/science/article/pii/S0888327023009585>.

[17] Umberto Robustelli, Matteo Cutugno, and Giovanni Pugliano. *Low-cost gnss and ppp-rtk: Investigating the capabilities of the u-blox zed-f9p module*（低成本 GNSS 与 PPP-RTK：研究 u-blox ZED-F9P 模块的能力）. *Sensors*, 23(13):6074, 2023.

[18] Antoni Rosinol, Marcus Abate, Yun Chang, and Luca Carlone. *Kimera: an open-source library for real-time metric-semantic localization and mapping*（Kimera：用于实时度量—语义定位与建图的开源库）. In *2020 IEEE International Conference on Robotics and Automation (ICRA)*, pages 1689–1696. IEEE, 2020.

[19] Lukas Rustler, Vojtech Volprecht, and Matej Hoffmann. *Empirical comparison of four stereoscopic depth sensing cameras for robotics applications*（面向机器人应用的四种立体深度相机实证比较）. *IEEE Access*, 13:67564–67577, 2025.

[20] David Schubert, Thore Goll, Nikolaus Demmel, Vladyslav Usenko, Jörg Stückler, and Daniel Cremers. *The tum vi benchmark for evaluating visual-inertial odometry*（用于评估视觉惯性里程计的 TUM-VI 基准）. In *2018 IEEE/RSJ International Conference on Intelligent Robots and Systems (IROS)*, pages 1680–1687. IEEE, 2018.

[21] Shinya Sumikura, Mikiya Shibuya, and Ken Sakurada. *Openvslam: A versatile visual slam framework*（OpenVSLAM：通用的视觉 SLAM 框架）. In *Proceedings of the 27th ACM International Conference on Multimedia*, pages 2292–2295, 2019.

[22] u-blox. *ZED-X20P-00B Data Sheet*（ZED-X20P-00B 数据手册）. u-blox AG. 文档编号 UBXDOC-963802114-12690。

[23] Vladyslav Usenko, Nikolaus Demmel, David Schubert, Jörg Stückler, and Daniel Cremers. *Visual-inertial mapping with non-linear factor recovery*（基于非线性因子恢复的视觉惯性建图）. *IEEE Robotics and Automation Letters*, 5(2):422–429, 2020. DOI: 10.1109/LRA.2019.2961227.

## 附录 A

### A. 更多基准测试结果

更多基准测试结果见表 V。

### B. GNSS/RTK 参考系统设置

GNSS 参考定位使用 ARK X20 RTK GPS 记录，该设备搭载 u-blox ZED-X20P 全频段 GNSS 接收机。RTK 改正数据来自距飞行地点约 18 km 的参考站，并通过 RTK2go NTRIP caster 经由智能手机热点提供的互联网连接传输。所有数据采集飞行期间均使用了该改正链路。

只有 RTK 固定解（MAVLink `fix_type = 6`）才会被接受为 GNSS 真值 [13]。根据 ZED-X20P 规格，在适当条件下，RTK 定位精度约为水平 `0.006 m + 1 ppm`、垂直 `0.01 m + 1 ppm` [22]。先前研究同样表明，在条件良好时，经过改正的低成本多频 GNSS 接收机可以达到厘米级定位精度 [17]。

草地和树冠上方的飞行能够持续保持可靠的 RTK 固定解，因此可以将其作为轨迹参考。然而，在森林树冠下，RTK 固定解是间歇性的，无法提供连续可靠的参考。研究人员无法明确确定这些中断的来源：树冠遮挡和多路径效应可能降低卫星测量质量，而蜂窝网络连接和改正数据流的可用性也可能影响 RTK 工作。因此，数据采集期间会监控 RTK 改正服务的可用性，但树冠下间歇出现的 RTK 固定解不被视为真值。这与以往关于树冠下 GNSS 性能下降的报告一致。Eren 等人报告，在重复的树冠下测量中，RTK 水平精度约为 1–12 cm [6]。

因此，开阔天空序列使用 RTK 固定解 GNSS 作为真值轨迹；树冠下 GNSS 仅保留为辅助定位信息，而轨迹一致性通过闭环约束进行评估。

### C. 数据集组织方式

每段 ForVis 序列都包含来自 RealSense D435i 和 OAK-D Pro Wide 的同步双目与惯性测量数据，以及采集元数据；如果可用，还包括 PX4 飞控日志。每个相机的记录均以独立的 EuRoC 格式数据集形式提供，以便于现有 VIO 流水线直接使用。

两套相机系统使用 Raspberry Pi 主机时钟，时间戳采用纳秒分辨率的 Unix 时间。因此，各数据流是通过时间戳对齐，而非通过硬件进行同步；两个独立相机系统中的对应帧之间可能存在较小的时间偏移。

完整目录结构包括标定、元数据、可选 RGB/深度数据和飞控日志，见附录 B 的图 2。作者还将提供一个转换脚本，用于从发布的序列生成 ROS bag。

### D. FAST 特征

不同环境的视觉内容也存在显著差异。树冠下序列包含最多的 FAST 特征，而树冠上方飞行中的特征最少。对于 OAK-D 相机，树冠下检测到的角点中位数为 10,212–11,096；草地为 5,805–7,104；树冠上方为 2,934–5,414。这反映了树冠下方存在更近、更具纹理的结构。

### E. 失败分析

表 VI 展示了各方法在鲁棒性方面的明显差异。SVO Pro 的失败率最高，为 12%；其次是 Kimera-VIO，为 11%；OKVIS2-X 和 Basalt 的失败率最低，均为 0%。大多数失败由尺度发散造成，尤其涉及 Stella-VSLAM、SVO Pro、OpenVINS 和 Kimera-VIO。ORB-SLAM3 是唯一出现进程失败和无 ATE 失败、但没有尺度发散或轨迹突跳的算法；而 SVO Pro 出现了 7 次瞬时轨迹突跳。整体而言，失败大多源于轨迹质量问题，而非软件崩溃。

表 VII 展示了不同环境之间的鲁棒性差异。树冠上方序列的失败率最高，为 20%；开阔草地为 4%；树冠下仅为 1%。树冠上方的多数失败由尺度发散引起，另外还有进程失败、无 ATE 和轨迹突跳。开阔草地的失败仅包括尺度发散与轨迹突跳；树冠下序列则表现出很强的鲁棒性，仅出现两次轨迹突跳。总体而言，结果表明，树冠上方环境对受测方法来说最具挑战性。

表 VIII 显示，各个具体序列的失败率也有明显区别。`abv_3` 的失败率最高，为 29%；其次是 `abv_2`，为 17%；再其次是 `abv_1`，为 14%，进一步证实树冠上方序列最具挑战性。相比之下，`can_1` 至 `can_4` 没有失败，而 `can_5` 和 `can_6` 的失败率均为 2%。开阔草地序列中，`mdw_1` 最困难，失败率为 7%；`mdw_2` 和 `mdw_3` 的失败率均为 2%。总体而言，序列层面的结果与环境层面的趋势一致。

### 表 V：7 种方法在 12 段序列和两种相机上的绝对轨迹误差

ATE 使用 SE(3) 对齐、RMSE 指标，单位为米。每个数值是 3 次运行的均值；尺度发散（超出 ×0.7–1.5）或发生瞬时轨迹突跳的运行会被排除。当有效运行少于 3 次时，上标表示参与统计的运行次数。“—”表示该单元格中没有运行产生可用轨迹。6 列树冠下结果使用米级 GNSS 参考评分，因此不能与 6 列开阔天空结果直接比较。

| 传感器 | 方法 | 草地 1 | 草地 2 | 草地 3 | 树冠上方 1 | 树冠上方 2 | 树冠上方 3 | 树冠下 1 | 树冠下 2 | 树冠下 3 | 树冠下 4 | 树冠下 5 | 树冠下 6 |
| ------ | ---- | -----: | -----: | -----: | ---------: | ---------: | ---------: | -------: | -------: | -------: | -------: | -------: | -------: |
| OAK-D Pro W | ORB-SLAM3 | 0.58 | 0.66 | 0.27 | — | 1.69² | 5.74 | 1.77 | 2.05 | 2.50 | 1.18 | 1.73 | 1.11 |
| OAK-D Pro W | OKVIS2-X | 0.43 | 0.25 | 0.28 | 0.76 | 1.24 | 6.29 | 1.66 | 2.31 | 2.48 | 1.36 | 1.93 | 1.70 |
| OAK-D Pro W | Basalt | 1.80 | 0.25 | 1.71 | 0.43 | 1.03 | 3.55 | 1.71 | 2.38 | 2.32 | 1.47 | 2.21 | 1.67 |
| OAK-D Pro W | Stella-VSLAM | 0.64 | 1.45 | 1.10 | 1.94 | 2.54 | 14.31 | 1.74 | 2.23 | 2.50 | 1.33 | 2.01 | 1.76 |
| OAK-D Pro W | SVO Pro | 1.09 | 0.48 | 0.62 | 1.06 | 1.31 | 4.40 | 1.66 | 2.31 | 2.49 | 1.43 | 1.79 | 1.86² |
| OAK-D Pro W | OpenVINS | 0.38 | 0.59 | 0.30 | 1.48 | 1.54 | 8.78 | 1.79 | 1.97 | 2.20 | 1.27 | 2.25 | 1.46 |
| OAK-D Pro W | Kimera-VIO | 0.86 | 1.72 | 0.44 | 5.98 | 11.81 | — | 2.59 | 2.05 | 3.30 | 1.49 | 2.94 | 1.74 |
| RealSense D435i | ORB-SLAM3 | 0.33 | 0.49 | 0.24 | 1.00 | 1.92 | 0.49 | 1.75 | 2.12 | 2.38 | 1.52 | 2.20 | 1.17 |
| RealSense D435i | OKVIS2-X | 0.42 | 0.37 | 0.46 | 0.78 | 1.25 | 6.20 | 1.78 | 2.73 | 2.41 | 1.74 | 2.17 | 1.97 |
| RealSense D435i | Basalt | 0.30 | 0.45 | 0.41 | 0.64 | 2.46 | 1.88 | 1.68 | 2.50 | 2.50 | 1.68 | 2.53 | 2.02 |
| RealSense D435i | Stella-VSLAM | 1.87 | 2.92 | 2.85 | 8.86 | 8.46¹ | — | 2.13 | 3.03 | 2.41 | 2.02 | 2.07 | 2.02 |
| RealSense D435i | SVO Pro | 0.63 | 0.64² | 0.75² | 0.48¹ | — | 5.38 | 1.80 | 2.62 | 2.25 | 1.91 | 1.92² | 2.09 |
| RealSense D435i | OpenVINS | — | 0.77 | 0.87 | 1.81 | 3.53 | — | 2.14 | 2.05 | 2.20 | 2.49 | 4.99 | 1.62 |
| RealSense D435i | Kimera-VIO | 1.66 | 5.19 | 2.01 | 8.47² | 12.52² | — | 2.17 | 2.17 | 2.78 | 1.31 | 2.11 | 1.94 |

### 表 VI：两种传感器合并统计的各方法失败分类

| 方法         | 运行次数 | 可用结果 | 进程失败 | 无 ATE | 尺度发散 | 轨迹突跳 | 失败率 |
| ------------ | -------: | -------: | -------: | -----: | -------: | -------: | -----: |
| ORB-SLAM3    |       72 |       68 |        3 |      1 |        0 |        0 |     6% |
| OKVIS2-X     |       72 |       72 |        0 |      0 |        0 |        0 |     0% |
| Basalt       |       72 |       72 |        0 |      0 |        0 |        0 |     0% |
| Stella-VSLAM |       72 |       67 |        0 |      0 |        5 |        0 |     7% |
| SVO Pro      |       72 |       63 |        0 |      0 |        2 |        7 |    12% |
| OpenVINS     |       72 |       66 |        0 |      0 |        6 |        0 |     8% |
| Kimera-VIO   |       72 |       64 |        0 |      0 |        8 |        0 |    11% |

### 表 VII：所有方法和传感器在不同环境下的失败分类

| 环境     | 运行次数 | 可用结果 | 进程失败 | 无 ATE | 尺度发散 | 轨迹突跳 | 失败率 |
| -------- | -------: | -------: | -------: | -----: | -------: | -------: | -----: |
| 开阔草地 |      126 |      121 |        0 |      0 |        3 |        2 |     4% |
| 树冠上方 |      126 |      101 |        3 |      1 |       18 |        3 |    20% |
| 树冠下方 |      252 |      250 |        0 |      0 |        0 |        2 |     1% |

### 表 VIII：所有方法和传感器在各个序列上的失败分类

| 序列  | 环境     | 运行次数 | 可用结果 | 崩溃 / 无 ATE | 保护机制失败（Guard） | 失败率 |
| ----- | -------- | -------: | -------: | ------------: | --------------------: | -----: |
| mdw_1 | 开阔草地 |       42 |       39 |             0 |                     3 |     7% |
| mdw_2 | 开阔草地 |       42 |       41 |             0 |                     1 |     2% |
| mdw_3 | 开阔草地 |       42 |       41 |             0 |                     1 |     2% |
| abv_1 | 树冠上方 |       42 |       36 |             3 |                     3 |    14% |
| abv_2 | 树冠上方 |       42 |       35 |             1 |                     6 |    17% |
| abv_3 | 树冠上方 |       42 |       30 |             0 |                    12 |    29% |
| can_1 | 树冠下方 |       42 |       42 |             0 |                     0 |     0% |
| can_2 | 树冠下方 |       42 |       42 |             0 |                     0 |     0% |
| can_3 | 树冠下方 |       42 |       42 |             0 |                     0 |     0% |
| can_4 | 树冠下方 |       42 |       42 |             0 |                     0 |     0% |
| can_5 | 树冠下方 |       42 |       41 |             0 |                     1 |     2% |
| can_6 | 树冠下方 |       42 |       41 |             0 |                     1 |     2% |

## 附录 B：数据集结构

数据集采用 EuRoC 格式组织，并提供脚本，以便在需要时将 EuRoC 格式转换为 ROS bag。

### 图 2：ForVis 单段飞行数据的目录结构

`[A]` 表示始终生成，`[O]` 表示可选，`[T]` 表示临时文件或目录。

```text
data/flights/dual_<YYYYMMDD_HHMMSS>[_<label>]/
├── d435i/                                      [A] 独立的 EuRoC 数据集
│   └── mav0/
│       ├── cam0/
│       │   ├── data/<ts_ns>.jpg                [A] 左红外图像，848×480，mono8
│       │   └── data.csv                        [A] 时间戳索引
│       ├── cam1/
│       │   ├── data/<ts_ns>.jpg                [A] 右红外图像，848×480
│       │   └── data.csv                        [A] 时间戳索引
│       └── imu0/data.csv                       [A] 陀螺仪与加速度计数据
│   ├── rgb/<ts_ns>.jpg                         [O] RGB 图像帧
│   ├── rgb.txt                                 [O] TUM RGB 索引
│   ├── depth/<ts_ns>.png                       [O] uint16 深度图，单位 mm
│   ├── depth.txt                               [O] TUM 深度索引
│   ├── intrinsics.json                         [O] RGB/深度相机内参
│   ├── metadata.json                           [A] 配置与结果
│   └── aruco_detections*.json                  [O] ArUco 检测结果
├── oak/                                        [A] 独立的数据集
│   └── mav0/
│       ├── cam0/
│       │   ├── data/<ts_ns>.jpg                [A] 左目图像，1280×800
│       │   └── data.csv                        [A] 时间戳索引
│       ├── cam1/
│       │   ├── data/<ts_ns>.jpg                [A] 右目图像，1280×800
│       │   └── data.csv                        [A] 时间戳索引
│       └── imu0/data.csv                       [A] 陀螺仪与加速度计数据
│   ├── rgb/<ts_ns>.jpg                         [O] RGB 图像，640×400
│   ├── rgb.txt                                 [O] TUM RGB 索引
│   ├── depth/<ts_ns>.png                       [O] uint16 深度图，单位 mm
│   ├── depth.txt                               [O] TUM 深度索引
│   ├── intrinsics.json                         [O] RGB/深度相机内参
│   ├── oak_calibration.json                    [A] 双目和 IMU 标定
│   ├── metadata.json                           [A] 配置与结果
│   └── aruco_detections*.json                  [O] ArUco 检测结果
├── d435i_recorder.log                          [A] D435i 记录器日志
├── oak_recorder.log                            [A] OAK-D 记录器日志
├── dual_metadata.json                          [A] 双相机采集的组合元数据
├── clock_sync.json                             [O] Pi 与飞控（FMU）时钟同步信息
├── ulg/<YYYYMMDD>_<HH_MM_SS>.ulg               [O] PX4 ULog
├── note.txt                                    [O] 采集后备注
├── segments.json                               [O] 数据集片段信息
└── .sync/                                      [T] 临时同步文件
```