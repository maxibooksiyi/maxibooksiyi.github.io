OKVIS: Open Keyframe-based Visual-Inertial SLAM  

之所以选择细看下OKVIS，是好像在哪里看到说和vins比较像  

vins-mono里面，最后进行数据集比较时，就只选择了OKVIS进行比较，并说OKVIS是一种最先进的单目和立体相机VIO。  
https://blog.csdn.net/xhtchina/article/details/122882308  
在这些实验中，我们将VINS-Mono和OKVIS进行了比较，这是一种最先进的单目和立体相机VIO。OKVIS是另一种基于优化的滑动窗口算法。我们的算法与OKVIS在许多细节上是不同的，如技术部分所示。我们的系统具有良好的初始化和回环功能。我们使用MH_03_median和MH_05_difficult两组序列来证明该方法的性能。为了简化表示，我们使用VINS来表示我们只使用单目VIO的方法，而VINS_loop表示含重定位和位姿图优化的完全版本。我们分别用OKVIS_Mono和OKVIS_stereo表示OKVIS使用单目和立体图像的结果。为了进行公平的比较，我们丢弃前100个输出，并使用接下来的150个输出对齐地面真值，并比较其余的估计器输出。  

https://blog.csdn.net/orange_littlegirl/article/details/102606150  
OKVIS，全称（Open Keyframe-based Visual-Inertial SLAM）。是基于紧耦合的双目VIO，论文在2014年12月首次发表，它由著名的苏黎世联邦理工学院自动系统实验室) 开发。
相关论文有两篇《Keyframe-Based Visual-Inertial Odometry Using Nonlinear Optimization》 和《Keyframe-Based Visual-Inertial SLAM Using Nonlinear Optimization》。随后在github开源：
https://github.com/ethz-asl/okvis。
okvis引入了一种基于关键帧的优化方法，其中一组非连续的过去相机姿态和一系列近期惯性状态，与惯性测量相关联，被用于非线性优化以及进行精确的轨迹估计。
okvis的代码，输出的只有6自由度的位姿，没有回环检测，没有地图，因此并不不是完整的SLAM。
okvis使用BRISK算法来进行特征点提取，同时okvis支持多个传感器之间的融合，如多个摄像头和imu之间的数据融合。
okvis的代码框架清晰，它包含了紧耦合和多传感器整合，代码实现清晰优雅。


https://mp.weixin.qq.com/s/i248aO34Q-A667CDyh5DKQ  
VINS和OKVIS性能差不多， OKVIS开发得更早一些， 后端优化的一些思想比如sliding window optimization也被DSO和VINS所借鉴。


https://zhuanlan.zhihu.com/p/52201256?utm_id=0  
OKVIS 和 VINS 比较  
系统级别上：  
VINS 具有自动初始化，在线外参标定，重定位，闭环检测，以及全局位姿图优化功能。OKVIS 不支持重定位，也没有闭环检测或校正方案。 VINS 相比 OKVIS 有更加完善和鲁棒的初始化以及闭环检测过程。  
CPU 使用率：  
在 OKVIS 和 VINS-MONO 之间，OKVIS 拥有更多的 CPU 使用率，主要是因为它使用 Harris 角点检测和 BRISK 特征点检测进行时间和立体匹配。  





可以看到OKVIS DSO 后端优化的都是关键帧，vins和ORBSLAM是否也是这样?  vins滑窗里不是只有关键帧。  



---

## OKVIS的前端匹配流程整理  

OKVIS是为数不多的和ORBSLAM一样前端采用特征点提取+描述子匹配方式的传统视觉SLAM，但是OKVIS的匹配采用的是全局暴力匹配。    

为什么跑来看OKVIS的前端的匹配呢，因为ORBSLAM的前端的匹配是投影匹配(而且限定搜索半径)，很容易跟丢，这个方法有其固有缺陷，那有没有其他的匹配方式呢，所以我想看看其他的前端采用特征点提取+描述子匹配方式的SLAM的做法，但可惜前端采用特征点提取+描述子匹配方式的SLAM确实很少（暂且不谈基于深度学习方法的），另一个就是OKVIS了，所以就看看OKVIS的前端的匹配是如何做的。    

OKVIS前端的代码在 https://github.com/ethz-asl/okvis/blob/master/okvis_frontend/src/Frontend.cpp ，不用害怕，直接去看，OKVIS的各部分代码还是分得很清晰的，前端Frontend.cpp里也就那么几个函数。  

对新来的图像进行特征点提取和描述子计算是在Frontend::detectAndDescribe函数里。  

计算好描述子之后就进入匹配流程了。  

匹配流程是在Frontend::dataAssociationAndInitialization函数里，这里主要讲的就是这块。  

下面是dataAssociationAndInitialization函数里的匹配流程  
```
Frontend::dataAssociationAndInitialization()
                │
                ├── 1. matchToKeyframes()
                │      ├── 3D–2D匹配（与最近三个关键帧做）
                │      └── 2D–2D匹配（与最近两个关键帧做）
                │
                ├── 2. doWeNeedANewKeyframe()
                │
                ├── 3. matchToLastFrame() （如果上一帧不是关键帧时执行，因为上一帧如果是关键帧则对应流程已经在matchToKeyframes里执行了）
                │      ├── 3D–2D匹配
                │      └── 2D–2D匹配
                │
                └── 4. matchStereo() （如果是双目时执行）
                       ├── 2D–2D匹配
                       ├── 3D–2D匹配
                       └── 2D–3D匹配


```

加上RANSAC步骤更为完整详细的流程如下    
```
Frontend::dataAssociationAndInitialization()
                │
                ├── 1. matchToKeyframes()
                │      ├── 3D–2D匹配（与最近三个关键帧做）
                │      │      └── DenseMatcher
                │      │             ├── 基于IMU预测的初始位姿把3D路标点投影到像素坐标系并筛选当前相机视野内的3D路标点
                │      │             ├── BRISK描述子暴力匹配
                │      │             ├── 基于预测投影与实际特征位置误差的 χ² 门控检验
                │      │             ├── assignbest()
                │      │             └── setBestMatch()
                │      ├── 2D–2D匹配（与最近两个关键帧做）
                │      │      └── DenseMatcher
                │      │             ├── BRISK描述子暴力匹配
                │      │             ├── 三角化有效性检验
                │      │             ├── assignbest() 
                │      │             └── setBestMatch()
                │      │
                │      └── RANSAC
                │             │
                │             ├── 已初始化
                │             │      └── 3D–2D RANSAC
                │             │             ├── 绝对位姿估计（GP3P，属于 PnP 类问题）
                │             │             └── 3D–2D 几何外点剔除
                │             │
                │             └── 未初始化
                │                    └── 2D–2D RANSAC
                │                         ├── 相对位姿估计（对极几何约束）
                │                         ├── 2D–2D 几何外点剔除
                │                         └── 初始化当前帧位姿
                │
                ├── 2. doWeNeedANewKeyframe()
                │
                ├── 3. matchToLastFrame() （如果上一帧不是关键帧时执行，因为上一帧如果是关键帧则对应流程已经在matchToKeyframes里执行了）
                │      ├── 3D–2D匹配
                │      │      └── DenseMatcher
                │      │             ├── 基于IMU预测的初始位姿把3D路标点投影到像素坐标系并筛选当前相机视野内的3D路标点
                │      │             ├── BRISK描述子暴力匹配
                │      │             ├── 基于预测投影与实际特征位置误差的 χ² 门控检验
                │      │             ├── assignbest()
                │      │             └── setBestMatch()
                │      │
                │      ├── 3D–2D RANSAC
                │      │     ├── 绝对位姿估计（GP3P，属于 PnP 类问题）
                │      │     └── 3D–2D 几何外点剔除
                │      │
                │      ├── 2D–2D匹配
                │      │      └── DenseMatcher
                │      │             ├── BRISK描述子暴力匹配
                │      │             ├── 三角化有效性检验
                │      │             ├── assignbest() 
                │      │             └── setBestMatch()
                │      │
                │      └── 如果尚未初始化
                │             └── 2D–2D RANSAC
                │                  ├── 相对位姿估计（对极几何约束）
                │                  └── 2D–2D 几何外点剔除
                │
                └── 4. matchStereo() （如果是双目时执行，无RANSAC）
                       ├── 2D–2D匹配
                       │      └── DenseMatcher
                       │             ├── BRISK描述子暴力匹配
                       │             ├── 三角化有效性检验
                       │             ├── assignbest() 
                       │             └── setBestMatch()
                       ├── 3D–2D匹配
                       │      └── DenseMatcher
                       │             ├── 基于IMU预测的初始位姿把3D路标点投影到像素坐标系并筛选当前相机视野内的3D路标点
                       │             ├── BRISK描述子暴力匹配
                       │             ├── 基于预测投影与实际特征位置误差的 χ² 门控检验
                       │             ├── assignbest()
                       │             └── setBestMatch()
                       └── 2D–3D匹配(就是3D–2D匹配)
                              └── DenseMatcher
                                     ├── 基于IMU预测的初始位姿把3D路标点投影到像素坐标系并筛选当前相机视野内的3D路标点
                                     ├── BRISK描述子暴力匹配
                                     ├── 基于预测投影与实际特征位置误差的 χ² 门控检验
                                     ├── assignbest()
                                     └── setBestMatch()

```
matchToKeyframes函数，matchToLastFrame函数，matchStereo函数的定义都是在Frontend.cpp里，不管是3D-2D的投影匹配还是2D-2D的匹配，他们底层最终都调用的DenseMatcher::match()，也就是都用的全局暴力描述子匹配。  

暴力匹配最终是在doWorkLinearMatching函数里实现，也就是假如A有m个描述子，B有n个描述子，那么doWorkLinearMatching函数里会进行 m*n 次比较。    
https://github.com/ethz-asl/okvis/blob/master/okvis_matcher/include/okvis/implementation/DenseMatcher.hpp  
```
// The threading worker. This matches a keypoint with every other keypoint to find the best match.
template<typename MATCHING_ALGORITHM_T>
void DenseMatcher::doWorkLinearMatching(
    MatchJob & my_job, MATCHING_ALGORITHM_T * matchingAlgorithm) {
  OKVIS_ASSERT_TRUE(std::runtime_error, matchingAlgorithm != NULL,
                    "matching algorithm is NULL");
  try {
    int start = my_job.iThreadID;
    distance_t const_distthres = matchingAlgorithm->distanceThreshold();
    if (useDistanceRatioThreshold_) {
      // When using the distance ratio threshold, we want to build a list of good matches
      // independent of the threshold first and then later threshold on the ratio.
      const_distthres = std::numeric_limits<distance_t>::max();
    }

    size_t sizeA = matchingAlgorithm->sizeA();
    for (size_t shortindexA = start; shortindexA < sizeA; shortindexA +=
        numMatcherThreads_) {
      if (matchingAlgorithm->skipA(shortindexA))
        continue;

      //typename DenseMatcher::distance_t tmpdist;
      std::vector<pairing_t> & aiBest = (*my_job.vMyBest)[shortindexA];

      // initialize the best match to be -1 (no match) and set the score to be the distance threshold
      // No matches worse than the distance threshold will get through.
      aiBest.resize(numBest_, pairing_t(-1, const_distthres));  //the best x matches for this feature from the long list

      size_t numElementsInListB = matchingAlgorithm->sizeB();
      for (size_t i = 0; i < numElementsInListB; ++i) {
        if (matchingAlgorithm->skipB(i)) {
          continue;
        }

        listBIteration(matchingAlgorithm, aiBest, shortindexA, i);

      }
      assignbest(static_cast<int>(shortindexA), *(my_job.vpairs),
                 *(my_job.vMyBest), my_job.mutexes, 0);  //this call assigns the match and reassigns losing matches recursively
    }
  } catch (const std::exception & e) {
    // \todo Install an error handler in the matching algorithm?
    std::cout << "\033[31mException in matching thread:\033[0m " << e.what();
  }
}
```


为什么是先3D-2D再2D-2D呢。  
OKVIS先3D-2D的投影匹配，是把最新帧里面的特征点和已有地图点建立起联系，也就是先跟踪已有的地图点，然后再进行2D-2D的匹配，是发掘出新的地图点。在 Match2D2D 模式下，OKVIS 会跳过那些已经存在并且已经初始化的 3D 路标点对应特征。    

下面具体说说这个匹配流程  

OKVIS 在每个新的 **MultiFrame（多相机图像帧，可以是单目相机帧也可以是双目相机帧）** 到达后，并不是先通过当前图像完成一次视觉位姿估计，而是首先利用上一时刻已经优化得到的状态，以及当前时刻之前的 IMU 测量，对当前帧进行 **IMU 传播（IMU propagation）**，从而得到当前帧的先验状态，包括**位姿、速度和IMU偏置**，并将这些状态加入 Estimator。此时得到的状态只是当前帧的**粗略估计状态**，而不是已经经过当前图像视觉约束优化后的最终位姿；它一方面作为后续非线性优化的初始值，另一方面也为已有 **3D 路标点（3D landmark）** 的投影以及后续几何一致性检验提供位姿依据。   
同时说明下，OKVIS 在正常运行中只有一个真正写入当前帧状态并送入后端优化的位姿初值，即由上一状态通过 IMU 传播得到的当前帧 T_WS。matchToKeyframes() 和 matchToLastFrame() 中的 3D–2D RANSAC 虽然内部采用 GP3P (OpenGV 提供的一个广义 P3P（Generalized P3P）算法)进行绝对位姿估计，但通过 GP3P 得到的绝对位姿仅用于RANSAC中识别并剔除错误的 3D–2D 观测(注意3D-2D匹配中的几何检验所用的投影位姿是通过 IMU 传播得到的当前帧位姿，不要和这个GP3P 得到的绝对位姿混了)，这个绝对位姿并不会写回到当前帧的 T_WS。只有在系统尚未初始化时，matchToKeyframes() 中的 2D–2D RANSAC 才会通过 estimator.set_T_WS() 真正修改当前帧位姿。     

随后，前端从当前图像中检测关键点并提取 BRISK 描述子，每个相机图像最多保留约 450 个关键点，之后进入数据关联阶段，即 dataAssociationAndInitialization()。OKVIS 首先考虑当前帧对已有路标点的跟踪，因此首先将当前帧与最近的最多 3 个关键帧（KeyFrame）进行 3D–2D 匹配。具体而言，历史关键帧中已经关联到有效 3D 路标点的特征作为参考特征，当前帧中的特征作为待匹配的候选特征。对于已经初始化的 3D 路标点，OKVIS 首先基于前面 IMU 传播得到的当前帧位姿，将 3D 路标点从世界坐标系变换并投影到当前相机的图像像素坐标系中，并据此判断其是否位于当前相机的有效视野内；对于位于视野外、位于相机后方或其他无法有效投影到当前图像中的路标点，则不再参与后续匹配。经过这一筛选后，仅对能够有效投影到当前图像中的已初始化 3D 路标点与当前帧特征进行后续描述子匹配。matchToKeyframes() 对最近的关键帧逐一进行这种匹配，最多处理 3 个关键帧；每次匹配都通过 DenseMatcher::match() 完成。    
`DenseMatcher::match()` 采用全局的**暴力匹配**机制，即遍历所有未被跳过的 A–B 特征对，而不是像 ORB-SLAM3 的典型 `SearchByProjection()` 那样，先根据 3D 路标点的预测投影位置调用 `GetFeaturesInArea()`，将候选特征限制在投影点附近的局部区域内。对于每一个参考特征与当前帧候选特征的组合，OKVIS 首先计算 BRISK 描述子的汉明距离；当前 `Frontend.cpp` 中设置的 BRISK 匹配距离阈值为 **60**，只有描述子距离小于该阈值的候选才会进一步进入投影几何验证。对于通过描述子距离门限的 3D–2D 候选，OKVIS 利用当前帧的**位姿预测**将参考特征对应的 3D 路标点投影到当前图像，并比较**预测投影位置与实际检测到的 2D 特征位置之间的投影误差**，结合特征测量和投影的不确定性，计算投影误差的马氏距离，并依据 $\chi^2$ 阈值进行门控检验；当前代码中的判定条件为 $\chi^2<4$。只有同时通过**描述子距离阈值**和**投影几何验证**的候选，才会进入该参考特征的最佳候选集合。对于每个参考特征，`DenseMatcher` 会保留最多 `numBest` 个最佳候选，当前配置下为 **4 个**；随后通过 `assignbest()` 对这些候选进行最终匹配分配：首先检查候选特征是否已经被其他参考特征占用，如果尚未占用则直接建立匹配；如果已经占用，则比较两个匹配的描述子距离，保留距离更小的匹配，并让被替换的参考特征递归尝试其第二、第三等候选。因此，最终得到的是一个尽可能满足**一对一对应**的匹配结果，随后再通过 `setBestMatch()` 将这一最终匹配写入 OKVIS 的路标点关联和观测关系中。  

这也与 OKVIS 论文中对其匹配策略的概括一致：首先对地图路标点进行暴力匹配，然后利用 IMU 积分得到的、带有不确定性的位姿预测，在图像坐标中进行 $\chi^2$ 外点检验。原话是：We perform brute-force matching against all of the map landmarks; outlier rejection is simply performed by applying a chi-square test in image coordinates by using the (uncertain) pose predictions obtained by IMU integration. （论文第 II. TIGHTLY COUPLED VISUAL-INERTIAL FUSION 部分里 C. Keypoint Matching and Keyframe Selection 这一小节）  

可以看到，和ORBSLAM不同，投影在 OKVIS 中主要不是用来决定在哪里搜索，而是在描述子暴力匹配产生候选之后，用来判断该候选是否满足当前位姿预测下的几何一致性。  

在此基础上，OKVIS 还会针对最近的最多 2 个关键帧进行 **2D–2D 匹配**，用于建立新的跨帧特征对应关系以及初始化新的单目路标点。这一阶段同样调用 `DenseMatcher::match()`，因此其描述子搜索仍然是全局的**暴力匹配**，而不是像 ORB-SLAM3 那样利用投影位置构造局部搜索窗口。对于新建立的 2D–2D 对应关系，可以进一步通过三角化判断其是否能够形成有效的 3D 路标点，并将其加入后续估计过程。  

这里需要特别区分 **3D–2D 和 2D–2D 的作用**。虽然两者在 OKVIS 中都可以调用同一个 `DenseMatcher::match()`，因此底层描述子搜索都属于全局的**暴力匹配**，但它们并不是简单地对同一批特征重复做两次匹配。**3D–2D 针对的是已经存在并已经建立 3D 关联的特征，其目标是继续跟踪已有的 3D 路标点；2D–2D 针对的是尚未建立可靠 3D 关联的特征，会跳过那些已经存在并且已经初始化的 3D 路标点对应特征，其目标则是建立新的跨帧特征对应关系，并进一步通过三角化初始化新的单目路标点。**

换句话说，对于一个已经拥有 3D 路标点的历史特征，可以基于当前帧的位姿估计，将对应的 3D 路标点从世界坐标系变换到当前相机坐标系，并通过相机模型投影到当前图像的二维像素坐标系(这个像素坐标用于匹配后几何一致性检验，匹配阶段不起作用，因为是暴力匹配)，和当前帧提取的2D特征点来进行 3D–2D 匹配；而对于那些还没有 3D 路标点的特征，则不存在可以进行投影的 3D 点，因此只能通过两帧各自提取的2D特征点暴力匹配后建立对应关系，再通过三角化获得新的 3D 路标点。  

因此，**2D–2D 并不是 3D–2D 的重复版本，而是负责产生新的 3D 路标点，2D–2D匹配时会跳过那些已经存在并且已经初始化的 3D 路标点对应特征，3D–2D 则主要负责跟踪已有的 3D 路标点。** 



在通过`matchToKeyframes`和关键帧做匹配之后，如果上一帧本身不是关键帧，OKVIS 还会通过 `matchToLastFrame()` 将当前帧与上一普通帧进行 **3D–2D 和 2D–2D 匹配**。这两个匹配同样通过 `matcher_->match()` 调用 `DenseMatcher`，因此从描述子搜索方式来看，仍然属于全局**暴力匹配**。

对于双目输入，OKVIS 还会进入专门的 `matchStereo()` 流程，在左右图像之间执行 **2D–2D、3D–2D 和 2D–3D** 匹配。这些匹配同样调用 `matcher_->match()`，因此底层使用的仍然是同一个全局**暴力描述子匹配器（exhaustive descriptor matcher）**。不同之处主要在于匹配两侧是否已经存在 3D 路标点，以及该匹配最终是用于建立左右图像之间的双目对应、关联已有路标点，还是初始化新的路标点。因此，从描述子搜索算法这个层面来看，OKVIS 并没有为不同匹配类型设计完全不同的搜索器，而是复用了统一的 `DenseMatcher`，再根据匹配类型执行不同的几何验证与后续处理。

上面就是OKVIS前端的匹配流程了。当然dataAssociationAndInitialization函数中的RANSAC部分我没有讲，因为我主要关注OKVIS是如何做匹配的，RANSAC可以参考前面所给的含有RANSAC部分的流程图。    

因此，从整个前端来看，OKVIS 并不是只有当前帧和关键帧之间的 3D–2D 匹配采用暴力匹配，而是其常规的 3D–2D、2D–2D 匹配，最终都调用的是 `DenseMatcher::match()`，底层都采用的同一种全局暴力描述子匹配框架。  

不过OKVIS里3D-2D的匹配才是投影匹配，2D-2D的匹配不是投影匹配。  

ORBSLAM里面则是有两个投影匹配，一个是帧间的投影匹配(本质还是3D-2D)，一个是局部地图点的投影匹配。  
说明一下ORBSLAM3里的帧间的投影匹配为什么本质还是3D-2D，因为投影匹配本质上是 3D→2D 的匹配，投影这个动作本身就是把 3D 点通过相机模型映射到2D图像。但在一些实现里，参考图像中的2D特征已经关联到了3D地图点，于是可以形成参考图像2D特征点 → 3D地图点 → 当前图像2D特征点的间接 2D–2D 关联。 从数据关联关系看它像 2D–2D，从实际匹配算法看仍然是 地图点（3D）→ 当前帧 2D。 ORBSLAM里的帧间投影匹配就是这样。   

![输入图片说明](picture/202609191808.png)  
ORBSLAM的帧间投影匹配，截自《视觉惯性SLAM：理论与源码解析》  
![输入图片说明](picture/202609191810.png)  
ORBSLAM的局部地图跟踪里的投影匹配，截自《视觉惯性SLAM：理论与源码解析》  

一个小细节注意下，ORBSLAM的局部地图跟踪里的投影匹配是把之前ORBSLAM的帧间投影匹配的点剔除掉了的，这点和OKVIS里的2D-2D的匹配是会跳过前面3D-2D匹配过的点有些类似。  

ORBSLAM的投影匹配是限制了搜索半径的，而OKVIS的投影匹配是全局范围的暴力匹配。这是两者投影匹配上的区别。这种设计的直接结果是：**OKVIS 不会因为当前预测投影与真实特征之间存在较大的像素偏差，就在最初的候选搜索阶段把正确匹配直接排除掉；只要两侧描述子仍然具有足够的相似性，它就有机会被全局匹配找到，再由后面的几何检验决定是否接受。** 相应的代价则是必须执行更多的描述子距离计算，因此计算量通常会明显高于利用投影窗口进行局部搜索的方法。 
而且OKVIS还有单纯的2D-2D的帧间匹配（不是投影匹配），而且也是用的暴力匹配，这样组合下来，OKVIS的前端的跟踪应该比ORBSLAM3要强许多，当然也有其缺点，就是计算量大。  

从S-MSCKF的论文RobustStereo Visual Inertial Odometry for Fast Autonomous Flight(2017)给的测试情况来看，可以看到OKVIS因为是描述子暴力匹配的方式，所以CPU占用率很高。      
![输入图片说明](picture/202609261013.png)


从 A Stereo Visual-Inertial SLAM Approach for Indoor Mobile Robots in Unknown Environments Without Occlusions(2019) 论文的测试结果来看，OKVIS是可以实时运行的，他们硬件平台是 Intel i7‑6700，内存 16G，系统是Ubuntu18.04，在跑euroc数据集时，20hz图像实时跑基本没有问题，下图b是展示的是跑euroc数据集时的运行帧率，OKVIS除了V1_02之外其他的运行帧率都达到20hz及以上，当然CPU占用率可能偏高，下图c是展示的是跑euroc数据集时的CPU占用率。这篇论文里的OKVIS的测试情况某种程度上说明描述子匹配用暴力匹配也是可行的，可以实时运行（不过具体我们还是要考虑到自己实际的特征点数量，图像帧率，算力平台等等）。        
![输入图片说明](picture/202609261049.png)  
![输入图片说明](picture/202609261050.png)

同时说明下，OKVIS 在正常运行中只有一个真正写入当前帧状态并送入后端优化的位姿初值，即由上一状态通过 IMU 传播得到的当前帧 T_WS。matchToKeyframes() 和 matchToLastFrame() 中的 3D–2D RANSAC 虽然内部采用 GP3P 进行绝对位姿模型估计，但该模型结果并未写回当前帧的 T_WS，而主要用于识别并剔除错误的 3D–2D 观测。只有在系统尚未初始化时，matchToKeyframes() 中的 2D–2D RANSAC 才会通过 estimator.set_T_WS() 真正修改当前帧位姿。  

---  



 


可以看到OKVIS因为是描述子暴力匹配的方式，所以CPU占用率很高。    
https://mp.weixin.qq.com/s/-0pfA9p1L8bTlRsYxGUYyg  
![输入图片说明](picture/1000192218.jpg)

