# 实例讲解SLAM位姿传给PX4前需要如何做坐标系变换——包含MAVROS和uXRCE-DDS两种情形   

## 坐标系变换基本原理 

在基于SLAM位姿实现PX4的自主定位时，其中的一个关键就是需要确定清楚板载ROS端发布的SLAM位姿话题需要符合什么样的body系和世界系，才能使得最终通过mavros或uXRCE-DDS传到PX4内的SLAM位姿满足PX4的定位需求，要弄清楚这个，我们需要先确定以下几样东西，PX4本身需要什么样的位姿，位姿经过mavros或uXRCE-DDS传送时做了怎样的坐标系变换。  

PX4本身需要什么样的位姿呢，给PX4使用的位姿的xyz和四元数得是来自无人机对应前右下(FRD) body系在同一北东地(NED)世界坐标系下的位姿。这个NED世界坐标系的XOY平面得是和真实世界水平面相平行的，z轴正方向是垂直朝下，它的原点你可以任意指定，x轴朝向在与z轴垂直的情况下可以任意指定，x轴方向不用和真实世界的地磁北一致，FRD body系中的下(down)也即z轴正方向得是垂直于无人机四轴所处平面且向下的方向，这个下是指无人机底部的方向，但不一定都对着地面，比如无人机在翻滚情形时，某个时刻无人机底部是朝着天空的，那么此时FRD body系的下就是指向天空了，FRD body系的前(front)一般和机头方向一致。   

注意在无GPS情况下基于SLAM位姿实现PX4的自主定位时所说到的东北天(ENU)或者北东地(NED)坐标系，这里面的“东”和“北”都不必是真实世界的东和北，但是天和地是指向真实世界的天和地的，方向和真实世界的水平面相垂直。其中ENU坐标系的x轴正方向朝“东”，y轴正方向朝“北”，z轴正方向朝天即垂直朝上，NED坐标系的x轴正方向朝“北”，y轴正方向朝“东”，z轴正方向朝地即垂直朝下。

本文所涉及到的坐标系东北天(ENU)、北东地(NED)、前左上(FLU)、前右下(FRD)都是右手系，它们名字中的三个方向由前至后都依次对应它们的xyz轴。   
如下图所示，图中红色为x轴，绿色为y轴，蓝色为z轴。
![输入图片说明](picture/202610121631.png)  

我们需要确保通过mavros或者uXRCE-DDS最终发到PX4里的SLAM位姿是无人机前右下(FRD) body系在北东地(NED)世界坐标系下的位姿，虽然PX4实际用的的横滚和俯仰是由EKF2模块基于飞控自身IMU的陀螺仪和加速度计估计得到，并不使用SLAM位姿里的横滚和俯仰，偏航和xyz则是来自于SLAM位姿，但我个人还是建议按照FRD这个body系标准去给PX4发送SLAM位姿，以防止一些极端情况如万向节死锁的出现，比如你body系的x轴是垂直于无人机四轴平面时就可能发生(本文末尾专门增设一节进行了这种情况的详细分析)，当然一般极少这样，万一出现PX4内部也有对应措施来避免万向节死锁，但是我个人还是习惯自己就提前把SLAM位姿的body系转换好，让PX4收到符合实际无人机机体的FRD body系。     


知道了PX4本身需要什么样的位姿之后，我们还需要知道mavros或者uXRCE-DDS在传送SLAM位姿给PX4时对SLAM位姿做了什么样的处理，这样从而可以反推得到我们需要给mavros或者uXRCE-DDS发送什么样的SLAM位姿。  

对于mavros中所进行的坐标系转换，可以参看我以前的文章《基于mavros源码详解px4-mavros中的ENU NED FLU FRD坐标系》，简单来说mavros会把ROS端位姿（即/mavros/vision_pose/pose话题中的位姿）的ENU世界系转为NED世界系，FLU body系转为FRD body系，所以想让PX4飞控端收到的是NED世界系下FRD body系的位姿，就给ROS端的mavros发送ENU世界系下的FLU body系的SLAM位姿;          
对于uXRCE-DDS，可以参看我以前的文章《ROS2下通过micro XRCE-DDS实现PX4基于SLAM位姿定位操作方法详解》，简单说一下uXRCE-DDS在把ROS2端的/fmu/in/vehicle_visual_odometry话题桥接到PX4内部的vehicle_visual_odometry uORB话题时不会对/fmu/in/vehicle_visual_odometry话题中的SLAM位姿做任何变换处理，所以需要自己在ROS端就把SLAM位姿转为PX4所需要的NED世界系下FRD body系的位姿。      

清楚了上面几点之后，那在用mavros或者uXRCE-DDS把SLAM位姿转给PX4前，需要对SLAM位姿做的坐标系变换的关键点就是两个:          
- 对于mavros情形    
找到当前SLAM位姿body系到FLU body系的旋转矩阵，把当前SLAM位姿的body系转为FLU body系，找到当前SLAM位姿世界系到ENU世界系的旋转矩阵，把当前SLAM位姿世界系转为ENU世界系。    
- 对于uXRCE-DDS情形   
找到当前SLAM位姿body系到FRD body系的旋转矩阵，把当前SLAM位姿的body系转为FRD body系，找到当前SLAM位姿世界系到NED世界系的旋转矩阵，把当前SLAM位姿世界系转为NED世界系。  

这些在代码上借助eigen可以轻松完成相应旋转操作。 

为什么说关键点是这两个，我们具体基于公式进行分析就可以看得很明白了：        
我们首先确定好几个坐标系，以及几个坐标系之间的变换矩阵，SLAM位姿中的世界系我这里写为$w$，我也称之为重力对齐后的世界系，因为带imu的SLAM一般会对世界系做重力对齐，其世界系一般都是重力对齐后的世界系，也就是世界系的z轴是垂直朝上的，世界系的XOY平面和真实世界水平面相平行。SLAM位姿中的body系写为$b$，一般是imu坐标系或者相机系，mavros情形时，变换后的世界系也就是东北天世界系写为$enu$，变换后的body系也就是前左上坐标系写为$flu$，uXRCE-DDS情形时，变换后的世界系也就是北东地世界系写为$ned$，变换后的body系也就是前右下坐标系写为$frd$。  

mavros情形时，这些坐标系的变换关系如下:  
$T^{\text{enu}}_{\text{flu}} = T^{\text{enu}}_{\text{w}} \cdot T^{\text{w}}_{\text{b}} \cdot T^{\text{b}}_{\text{flu}}$   
对应代码  
```
//w 重力对齐后的世界系  enu 东北天坐标系  flu 前左上坐标系  b body坐标系（相机系或imu坐标系）
Eigen::Isometry3d T_enu_flu ,T_w_b ,T_enu_w ,T_b_flu  ;  //变换矩阵  
T_enu_flu = T_enu_w * T_w_b * T_b_flu    
```
uXRCE-DDS情形，这些坐标系的变换关系如下:  
$T^{\text{ned}}_{\text{frd}} = T^{\text{ned}}_{\text{w}} \cdot T^{\text{w}}_{\text{b}} \cdot T^{\text{b}}_{\text{frd}}$   
对应代码  
```
//w 重力对齐后的世界系  ned 北东地坐标系  frd 前右下坐标系  b body坐标系（相机系或imu坐标系）
Eigen::Isometry3d T_ned_frd ,T_w_b ,T_ned_w ,T_b_frd  ;  //变换矩阵  
T_ned_frd = T_ned_w * T_w_b * T_b_frd    
```
这里对代码里的命名方式做下说明，避免造成理解的不统一，本文使用的T_target_source的命名方式。        
T_target_source也就是source坐标系在target坐标系下的位姿（包括平移和旋转），代码中的T_target_source对应公式中的$T^{\text{target}}_{\text{source}}$，也就是把source坐标系下的点的坐标，变换到target坐标系下，得到target坐标系下对应的坐标值，就左乘T_target_source就可以了，如下所示。  
```
Eigen::Isometry3d T_target_source;
Eigen::Vector3d p_targe ,p_source;
p_target = T_target_source * p_source;
```

所以我们对SLAM位姿所做的坐标系变换其实就是以下操作：    
mavros情形时，把ROS端的SLAM位姿$T^{\text{w}}_{\text{b}}$（body系在相应重力对齐世界系下的位姿）推导得到FLU body坐标系在ENU坐标系下的位姿$T^{\text{enu}}_{\text{flu}}$，只需要确定好$T^{\text{enu}}_{\text{w}}$和$T^{\text{b}}_{\text{flu}}$这两个变换矩阵即可，而且只用确定$T^{\text{enu}}_{\text{w}}$和$T^{\text{b}}_{\text{flu}}$中的旋转矩阵部分即$R^{\text{enu}}_{\text{w}}$和$R^{\text{b}}_{\text{flu}}$，平移向量都是(0,0,0)，因为body坐标系和FLU坐标系的原点是重合的，SLAM中重力对齐后的世界系和ENU坐标系的原点也是重合的。


uXRCE-DDS情形时，把ROS2端的SLAM位姿$T^{\text{w}}_{\text{b}}$（body系在相应重力对齐世界系下的位姿）推导得到FRD body坐标系在NED坐标系下的位姿$T^{\text{ned}}_{\text{frd}}$，只需要确定好$T^{\text{ned}}_{\text{w}}$和$T^{\text{b}}_{\text{frd}}$这两个变换矩阵即可，同样也只用确定$T^{\text{ned}}_{\text{w}}$和$T^{\text{b}}_{\text{frd}}$中的旋转矩阵部分即$R^{\text{ned}}_{\text{w}}$和$R^{\text{b}}_{\text{frd}}$，平移向量都是(0,0,0)，因为body坐标系和FRD坐标系的原点是重合的，SLAM中重力对齐后的世界系和NED坐标系的原点也是重合的。     


对于mavros情形，因为大多数带有imu的SLAM都会做重力对齐，所以其世界系的XOY平面自然是和真实世界水平面相平行的，天生就是ENU坐标系了，理论上可以不用对世界系做变换，也就是$T^{\text{enu}}_{\text{w}}$中的旋转矩阵$R^{\text{enu}}_{\text{w}}$赋值为单位矩阵，就可以实现PX4基于SLAM位姿的定点飞行了，因为世界系的x轴朝哪都是可以的（XOY平面和水平面平行的情况下），但如果我们想指点飞行的时候也方便些，一般习惯让ROS端的ENU世界系的x轴正方向和初始机头方向一致，即板载端的初始偏航为0，无人机初始机头方向就是朝“东”，注意这里的“东”不是真实物理世界的东，这样无人机向前x为正，向左y为正，向上z为正，也比较符合人的一个直观感受，相比于比如无人机向左x为正，向后y为正，向上z为正，自己对比感受一下是不是，x轴正方向和初始机头方向一致，发期望位置点的时候自己也可以比较清晰，不容易混乱，哪怕此时PX4端看到显示的初始偏航是90度，不用管，不影响我们ROS端的一个使用和体验。对于uXRCE-DDS情形呢，因为ROS端的世界系就是NED坐标系，也是可以让ROS端的NED世界系的x轴正方向和初始机头方向一致，板载端的初始偏航为0（此时飞控端的初始偏航也是0），让无人机向前x为正，向右y为正，向下z为正，此时无人机初始机头方向就是朝“北”，注意这里的“北”不是真实物理世界的北，而且uXRCE-DDS情形下用`/fmu/in/trajectory_setpoint`发送的期望位置也是NED坐标系下的位置坐标（见下面图片展示的/fmu/in/trajectory_setpoint话题对应的TrajectorySetpoint消息类型的说明），mavros时发送期望位置是ENU坐标系下的位置坐标。所以不管是mavros情形还是uXRCE-DDS情形，一般为了ROS端的使用方便会把ENU世界系(mavros情形)/NED世界系(uXRCE-DDS情形)绕z轴旋转下使得ROS端的世界系的x轴方向和无人机初始机头方向一致，也即是和FLU body系(mavros情形)/FRD body系(uXRCE-DDS情形)的x轴方向一致，此时ROS端的初始位姿偏航也即为0。          

https://docs.px4.io/main/zh/ros2/offboard_control （PX4给的ROS2 uXRCE-DDS情形下offboard示例代码）      
https://docs.px4.io/main/zh/middleware/dds_topics （ROS2 uXRCE-DDS情形下完整话题名单）     
https://docs.px4.io/main/zh/msg_docs/TrajectorySetpoint （/fmu/in/trajectory_setpoint话题对应的px4_msgs::msg::TrajectorySetpoint消息类型）     
![输入图片说明](picture/202610161125.png)

  
SLAM位姿里的body系呢，以imu为body系为例，imu的安装方位角度可能各不相同，一般和无人机本身的FLU或者FRD坐标系不一致，一般需要做一下变换。（文末最后增设的一节详细讲了我为什么建议这么做）        




同时说明下mavros是ROS1和ROS2都可以使用，uXRCE-DDS则是只能在ROS2使用。               


下面以双目IMU模式时的vinsfusion为例，进行mavros情形和uXRCE-DDS情形时SLAM位姿坐标系转换具体操作的讲解与说明，而且包括基于D435i的imu的vinsfusion和基于飞控imu的vinsfusion两种情况，看懂了之后其他的SLAM可以参照进行处理，不复杂。      
首先对vinsfusion输出的位姿做下基本说明  
## vins-fusion位姿基本说明  

vins发出的话题有这些  
```
/vins_fusion/camera_pose
/vins_fusion/camera_pose_visual
/vins_fusion/extrinsic
/vins_fusion/image_track
/vins_fusion/imu_propagate
/vins_fusion/key_poses
/vins_fusion/keyframe_point
/vins_fusion/keyframe_pose
/vins_fusion/margin_cloud
/vins_fusion/odometry
/vins_fusion/path
/vins_fusion/point_cloud
```
其中位姿话题是/vins_fusion/camera_pose 、/vins_fusion/imu_propagate 、/vins_fusion/odometry，都是nav_msgs::Odometry类型。     
 
下面依次介绍下这三个位姿话题。  

- /vins_estimator/odometry     
是vinsfusion后端优化后的IMU坐标系/body系位姿和速度，它的发布频率一般等于图像话题频率或是图像话题频率的二分之一(开启多线程的情况下)。    

- /vins_estimator/imu_propagate     
是IMU前向传播得到的最新IMU坐标系/body系位姿和速度。 
propagate是传播的意思。    

/vins_estimator/imu_propagate话题的具体发布的代码位置如下  
/vins_estimator/src/estimator/estimator.cpp  
```
// 输入一个imu的量测
// 填充了accBuf和gyrBuf
void Estimator::inputIMU(double t, const Vector3d &linearAcceleration, const Vector3d &angularVelocity)
{
    mBuf.lock();
    accBuf.push(make_pair(t, linearAcceleration));
    gyrBuf.push(make_pair(t, angularVelocity));
    //printf("input imu with time %f \n", t);
    mBuf.unlock();

    // 如果已经初始化了
    if (solver_flag == NON_LINEAR)
    {
        mPropagate.lock();
        fastPredictIMU(t, linearAcceleration, angularVelocity);
        pubLatestOdometry(latest_P, latest_Q, latest_V, t);
        mPropagate.unlock();
    }
}

```
/vins_estimator/imu_propagate话题它以最新图像帧经过后端优化得到的IMU位姿和速度作为IMU前向传播的初始状态，利用陀螺仪、加速度计测量及估计的零偏进行IMU前向传播。在两次图像优化之间，每一条新的IMU测量都以上一次传播得到的latest_P、latest_Q、latest_V为初始状态继续积分；当新的图像帧完成后端位姿优化后，则将传播的初始状态更新为优化后的最新状态，并继续基于缓存中的IMU测量数据进行前向传播。    

/vins_estimator/imu_propagate的话题频率和imu的话题频率是基本一致的，所以它的频率高实时性好，相比于/vins_fusion/odometry而言，但精度相比/vins_fusion/odometry而言会低一些。     
![输入图片说明](picture/2026-05-03%2021-35-14%E5%B1%8F%E5%B9%95%E6%88%AA%E5%9B%BE.png)


- /vins_estimator/camera_pose  
是相机坐标系在世界系下的位姿，它的发布频率和/vins_estimator/odometry话题一致。    
对应代码是： 
/vins_estimator/src/utility/visualization.cpp  
```
void pubCameraPose(const Estimator &estimator, const std_msgs::Header &header)
{
    int idx2 = WINDOW_SIZE - 1;

    if (estimator.solver_flag == Estimator::SolverFlag::NON_LINEAR)
    {
        int i = idx2;

        Vector3d P = estimator.Ps[i] + estimator.Rs[i] * estimator.tic[0];
        Quaterniond R = Quaterniond(estimator.Rs[i] * estimator.ric[0]);

        nav_msgs::Odometry odometry;
        odometry.header = header;
        odometry.header.frame_id = "world";

        odometry.pose.pose.position.x = P.x();
        odometry.pose.pose.position.y = P.y();
        odometry.pose.pose.position.z = P.z();

        odometry.pose.pose.orientation.x = R.x();
        odometry.pose.pose.orientation.y = R.y();
        odometry.pose.pose.orientation.z = R.z();
        odometry.pose.pose.orientation.w = R.w();

        pub_camera_pose.publish(odometry);
    }
}
```
重点是这两句：
```
Vector3d P = estimator.Ps[i] + estimator.Rs[i] * estimator.tic[0];
Quaterniond R = Quaterniond(estimator.Rs[i] * estimator.ric[0]);
```
其中：
```
estimator.Ps[i]
estimator.Rs[i]
```
是IMU坐标系/body系在世界系下的位姿；
```
estimator.tic[0]
estimator.ric[0]
```
是IMU到camera0的外参。

所以：
```
P_wc = P_wi + R_wi * t_ic
R_wc = R_wi * R_ic
```
也就是：
```
T_w_c = T_w_i * T_i_c
```
因此/vins_estimator/camera_pose表示的是camera0相机坐标系在世界坐标系下的位姿。



我们实际使用一般是用的/vins_estimator/odometry或/vins_estimator/imu_propagate，/vins_estimator/odometry是后端优化过后的结果，因为经过了后端优化后才输出，所以时延会略大些，且刷新频率较低，但精度相对高些；而/vins_estimator/imu_propagate是imu预积分得到的结果，频率高实时性好，但是精度会相对低一些，不过不管用哪个，两个位姿对应的body系和世界系都是一样的，都是重力对齐世界系下的imu坐标系的位姿。    

位姿话题/vins_estimator/odometry或/vins_estimator/imu_propagate对应的body系是imu坐标系这个很清楚，那它们对应的重力对齐世界系具体是什么样的呢，这其中的关键就是世界系x轴的朝向，因为z轴自然是垂直朝上的，这个我们来看下一小节。   

### vinsfusion重力对齐世界系的确定 

vinsfusion的重力对齐世界系其实在之前的文章《vinsfusion初始化中重力对齐世界系的x轴朝向分析》里有详细讲解。    

这里也简单说一下其中的结论，双目IMU时，vinsfusion重力对齐世界系的x轴方向是由初始时刻IMU的x轴的水平投影方向决定的，所以初始时刻的IMU坐标系在重力对齐世界系下的位姿的偏航是0。  


清楚了vinsfusion的重力对齐世界系后，下面对于body系也就是imu坐标系常见的两种情况进行实例分析，一种就是用D435i的imu时，一种是用PX4飞控的imu时，在这两种body系情况下，对每种情况在mavros和uXRCE-DDS情形时具体如何对vinsfusion的位姿（用/vins_estimator/odometry话题为例）做坐标系变换进行讲解分析，并给出具体实现代码。  

## 基于D435i的IMU 
D435i的IMU坐标系和D435i的相机系的朝向是一样的，不知道是不是故意这么做的，所以进行相机IMU外参标定的时候，相机和IMU之间的旋转矩阵是一个接近单位矩阵的三阶矩阵。  
https://github.com/realsenseai/librealsense/blob/v2.35.0/doc/d435i.md  
![输入图片说明](picture/202604271943.png)

    The positive x-axis points to the right.
    The positive y-axis points down.
    The positive z-axis points forward


这是D435i静止镜头朝前正放着的时候，D435i的imu话题/camera/imu的数据，其中加速度计y轴的数值是-g，说明D435i静止镜头朝前正放着的时候，D435i的imu坐标系的y轴正方向是垂直朝下的，也印证了上面的说法。  
这里说明一下，对于常见的IMU加速度计，在忽略重力在该轴上的分量以及传感器偏置等因素时，物体沿IMU坐标系某一轴的正方向产生加速度，该轴的加速度计读数通常为正；沿该轴负方向产生加速度时，该轴读数通常为负。而物体静止时，加速度计各轴读数的正负与重力沿相应轴的方向相反。这是因为加速度计测量的是比力，而不是直接测量物体的加速度。例如，若IMU的Z轴正方向是竖直朝上，重力方向则是Z轴的负方向，则静止时Z轴读数约为$+9.8\,\mathrm{m/s^2}$；若Z轴正方向竖直向下，则读数约为$-9.8\,\mathrm{m/s^2}$。  
![输入图片说明](picture/202604281036.png)  

然后vinsfusion中/vins_estimator/odometry或/vins_estimator/imu_propagate话题对应的位姿是以imu为body系，它的世界系是初始时刻的imu坐标系做了重力对齐后的坐标系，同时前面有结论重力对齐世界系的x轴方向是和初始时刻IMU的x轴的水平投影方向一致的，所以最终重力对齐世界系的y轴朝前，x轴朝右边，z轴朝上，如下图所示，当然理论上初始世界系的原点和初始imu坐标系的原点是重合的，这里为了方便展示就分开画了，不影响理解，关键是世界系的xyz轴方向。      

![输入图片说明](picture/202610152237.png)

### mavros情形  
   
mavros情形时，我们所需要做的坐标系转换如下图所示  
![输入图片说明](picture/202610152048.png)  
由图可知，关键是确定两个旋转矩阵$R_{w}^{\text{ned}}$和$R_{\text{frd}}^{\,b}$，对应下面代码中的rotation_matrix_ned_w 和rotation_matrix_b_frd ，旋转矩阵的确定有小技巧，如果是这种90度倍速的旋转，对应的旋转矩阵可以肉眼推算出来，对比两个坐标系xyz轴的对应关系。 

比如w坐标系的x轴朝向和enu坐标系的y轴朝向相反，那就在旋转矩阵，纵向为x_w，横向为y_enu的位置写-1，再比如flu坐标系的x轴朝向和b坐标系的z轴朝向一致，那就在旋转矩阵，纵向为x_flu，横向为z_b的位置写1，其他的以此类推便可以很轻松得到旋转矩阵$R_{w}^{\text{enu}}$和$R_{\text{flu}}^{\,b}$，即下面代码中的rotation_matrix_enu_w和rotation_matrix_b_flu。  
也可以利用本文末尾最后增设的一节里所介绍到的旋转矩阵基础知识，如旋转矩阵$R_{w}^{\text{enu}}$每列的三个元素依次表示w坐标系x、y、z坐标轴在enu坐标系x、y、z坐标轴上的投影分量(带符号的比例值，最大为1，最小为-1)，这样也可以很快写出$R_{w}^{\text{enu}}$和$R_{\text{flu}}^{\,b}$。     

$
\mathbf p_{\text{enu}}=
R_{w}^{\text{enu}}
\mathbf p_{\text{w}}
$

$
\mathbf p_{\text{b}}=
R_{flu}^{\text{b}}
\mathbf p_{\text{flu}}
$

$
\begin{bmatrix}
x_{\text{enu}}\\
y_{\text{enu}}\\
z_{\text{enu}}
\end{bmatrix}=
R_w^{\text{enu}}
\begin{bmatrix}
x_{\text{w}}\\
y_{\text{w}}\\
z_{\text{w}}
\end{bmatrix}
$

$
\begin{bmatrix}
x_{\text{b}}\\
y_{\text{b}}\\
z_{\text{b}}
\end{bmatrix}=
R_{flu}^{\text{b}}
\begin{bmatrix}
x_{\text{flu}}\\
y_{\text{flu}}\\
z_{\text{flu}}
\end{bmatrix}
$

![](picture/202610152217.png)  

![](picture/202610152325.png)


```
Eigen::Isometry3d T_enu_w ,T_b_flu ;
Eigen::Matrix3d rotation_matrix_enu_w ,rotation_matrix_b_flu ;
Eigen::Vector3d t_enu_w ,t_b_flu ;

    t_enu_w <<  0, 0, 0;
    rotation_matrix_enu_w << 0, 1, 0,
                            -1 , 0, 0,
                             0, 0, 1;
    T_enu_w.linear() = rotation_matrix_enu_w ;
    T_enu_w.translation() = t_enu_w;

    t_b_flu <<  0, 0, 0;
    rotation_matrix_b_flu << 0, -1, 0,
                          0 , 0, -1,
                          1, 0, 0;
    T_b_flu.linear() = rotation_matrix_b_flu ;
    T_b_flu.translation() = t_b_flu;
```
这里再说明一下，其实这个世界系你不处理也是可以的，它天然符合东北天世界系的要求，也就是rotation_matrix_enu_w可以赋值为单位矩阵，只是如果我们如果为了后面在ROS端发送期望位置等指令方便，一般习惯让ROS端的ENU世界系的x轴正方向和初始机头方向一致，这样板载端的初始偏航为0，此时无人机向前x为正，向左y为正，向上z为正，我们设置期望位置坐标时也方便。所以就把世界系绕z轴转一下使得世界系的x轴正方向和初始机头方向一致，不转或者绕z轴转到其他方向(XOY平面依旧和水平面平行)，无人机也是可以基于这个世界系完成定点飞行的，但发期望位置可能就麻烦一些。             


给出此时对应的完整坐标系转换代码vinsfusion_to_mavros.cpp（ROS1环境下），实现订阅vinsfusion发出的/vins_estimator/odometry位姿话题，并把其body系转为FLU body系，世界系转为x轴方向和初始机头方向一致的ENU世界系，把坐标系转换后的位姿赋值给/mavros/vision_pose/pose话题并发布出来给mavros订阅。   
```
#include <ros/ros.h>
#include <geometry_msgs/PoseStamped.h>

#include <Eigen/Eigen>
#include <nav_msgs/Odometry.h>

#include "math_utils.h"


Eigen::Vector3d pos_drone_slam;
Eigen::Quaterniond q_slam;
Eigen::Vector3d Euler_slam;



//w 重力对齐后的世界系  enu 东北天坐标系  flu 前左上坐标系  b body坐标系（相机系或imu坐标系）
Eigen::Isometry3d T_enu_flu ,T_w_b ,T_enu_w ,T_b_flu  ;  //变换矩阵  

Eigen::Matrix3d rotation_matrix_enu_w,rotation_matrix_b_flu,rotation_matrix_w_b,rotation_matrix_enu_flu;

Eigen::Vector3d t_enu_w,t_b_flu,t_w_b,t_enu_flu;


Eigen::Quaterniond q_enu_flu;


void slam_cb(const nav_msgs::Odometry::ConstPtr &msg)

{

    t_enu_w <<  0, 0, 0;
    rotation_matrix_enu_w << 0, 1, 0,
                         -1 , 0, 0,
                          0, 0, 1;


    T_enu_w.linear() = rotation_matrix_enu_w;
    T_enu_w.translation() = t_enu_w;


    t_b_flu <<  0, 0, 0;

    rotation_matrix_b_flu << 0, -1, 0,
                          0 , 0, -1,
                          1, 0, 0;


    T_b_flu.linear() = rotation_matrix_b_flu;
    T_b_flu.translation() = t_b_flu;

    pos_drone_slam = Eigen::Vector3d(msg->pose.pose.position.x, msg->pose.pose.position.y, msg->pose.pose.position.z);

    q_slam = Eigen::Quaterniond(msg->pose.pose.orientation.w, msg->pose.pose.orientation.x, msg->pose.pose.orientation.y, msg->pose.pose.orientation.z);

    rotation_matrix_w_b = q_slam.toRotationMatrix();


    T_w_b.linear() = rotation_matrix_w_b;
    T_w_b.translation() = pos_drone_slam;


    T_enu_flu = T_enu_w * T_w_b * T_b_flu;

    t_enu_flu = T_enu_flu.translation();
    rotation_matrix_enu_flu  = T_enu_flu.linear();
    q_enu_flu=Eigen::Quaterniond(rotation_matrix_enu_flu);//旋转矩阵转为四元数
    q_enu_flu.normalize();//转为四元数之后，需要进行归一化

}




int main(int argc, char **argv)
{
    ros::init(argc, argv, "vinsfusion_to_mavros");
    ros::NodeHandle nh;

    ros::Subscriber slam_sub = nh.subscribe<nav_msgs::Odometry>("/vins_estimator/odometry", 100, slam_cb);

    ros::Publisher vision_pub = nh.advertise<geometry_msgs::PoseStamped>("/mavros/vision_pose/pose", 10);


    //the setpoint publishing rate MUST be faster than 2Hz
    ros::Rate rate(15.0);



    ros::Time last_request = ros::Time::now();

    while(ros::ok()){
    


        geometry_msgs::PoseStamped vision;
 

        vision.pose.position.x = t_enu_flu.x();
        vision.pose.position.y = t_enu_flu.y();
        vision.pose.position.z = t_enu_flu.z();

        vision.pose.orientation.x = q_enu_flu.x();
        vision.pose.orientation.y = q_enu_flu.y();
        vision.pose.orientation.z = q_enu_flu.z();
        vision.pose.orientation.w = q_enu_flu.w();



        vision.header.stamp = ros::Time::now();
        vision_pub.publish(vision);

        ros::spinOnce();
        rate.sleep();
    }

    return 0;
}


```


### ROS2 uXRCE-DDS情形    
uXRCE-DDS是在ROS2情形下使用的  
ros2版本的vinsfusiongpu可见：https://github.com/zinuok/VINS-Fusion-ROS2

此时我们需要做的坐标系变换如下图所示  

![输入图片说明](picture/202610161318.png)

同样，关键是确定两个旋转矩阵$R_{w}^{\text{ned}}$和$R_{\text{frd}}^{\,b}$，代码中是rotation_matrix_ned_w 和rotation_matrix_b_frd ，旋转矩阵的确定还是用上面所说的小技巧，可以轻松得到。  
$\begin{pmatrix} x_{\text{ned}} \\ y_{\text{ned}} \\ z_{\text{ned}} \end{pmatrix} = \overset{ \begin{array}{ccc} x_w & y_w & z_w \end{array} }{ \begin{pmatrix} 0 & 1 & 0 \\ 1 & 0 & 0 \\ 0 & 0 & -1 \end{pmatrix} }$

$\begin{pmatrix} x_{\text{b}} \\ y_{\text{b}} \\ z_{\text{b}} \end{pmatrix} = \overset{ \begin{array}{ccc} x_{\text{frd}} & y_{\text{frd}} & z_{\text{frd}} \end{array} }{ \begin{pmatrix} 0 & 1 & 0 \\ 0 & 0 & 1 \\ 1 & 0 & 0 \end{pmatrix} }$
```
Eigen::Isometry3d T_ned_w ,T_b_frd ;
Eigen::Matrix3d rotation_matrix_ned_w ,rotation_matrix_b_frd ;
Eigen::Vector3d t_ned_w ,t_b_frd ;

    t_ned_w <<  0, 0, 0;
    rotation_matrix_ned_w << 0, 1, 0,
                             1 , 0, 0,
                             0, 0, -1;
    T_ned_w.linear() = rotation_matrix_ned_w ;
    T_ned_w.translation() = t_ned_w;

    t_b_frd <<  0, 0, 0;
    rotation_matrix_b_frd << 0, 1, 0,
                          0 , 0, 1,
                          1, 0, 0;
    T_b_frd.linear() = rotation_matrix_b_frd ;
    T_b_frd.translation() = t_b_frd;
```

下面给出完整ROS2坐标系转换节点代码，订阅vinsfusion发出的/vins_estimator/odometry位姿话题，并把其body系转为FRD body系，世界系转为x轴方向和初始机头方向一致的NED世界系，把坐标系转换后的位姿赋值给/fmu/in/vehicle_visual_odometry话题并发布出来，uXRCE-DDS会将/fmu/in/vehicle_visual_odometry话题桥接到PX4内的vehicle_visual_odometry uORB话题。  
注意功能包内需要包含功能包需要包含px4_msgs(https://github.com/PX4/px4_msgs)
也注意 PX4 的 VehicleOdometry.q 使用 [w, x, y, z] 顺序（与 ROS 的 (x, y, z, w) 不同）  
因为vinsfusion的位姿话题不输出协方差，所以这里没有在代码里对/fmu/in/vehicle_visual_odometry中的位置和角度的方差赋值。 
代码中更多赋值项的讲解可以看我以前的文章《ROS2下通过micro XRCE-DDS实现PX4基于SLAM位姿定位操作方法详解》   

```
#include <cstdint>
#include <cstdio>
#include <chrono>
#include <cmath>
#include <algorithm>
#include <iostream>
#include <memory>
#include <string>
#include <limits>  // 用于std::numeric_limits<double>::quiet_NaN()

#include <rclcpp/rclcpp.hpp>
#include <nav_msgs/msg/odometry.hpp>
#include <px4_msgs/msg/vehicle_odometry.hpp>
#include <Eigen/Dense>
#include <Eigen/Geometry>

using namespace std::chrono_literals;

class slam_to_uxrce_dds : public rclcpp::Node
{
public:
    slam_to_uxrce_dds() : Node("slam_to_uxrce_dds")
    { 
        //w 重力对齐后的世界系  ned 北东地坐标系  frd 前右下坐标系  b body坐标系（相机系或imu坐标系）
        // T_ned_w
        Eigen::Matrix3d rotation_matrix_ned_w;
        Eigen::Vector3d t_ned_w;
        t_ned_w << 0, 0, 0;
        rotation_matrix_ned_w <<  0,  1,  0,
                                  1,  0,  0,
                                  0,  0, -1;
        T_ned_w = Eigen::Isometry3d::Identity();
        T_ned_w.linear() = rotation_matrix_ned_w;
        T_ned_w.translation() = t_ned_w;

        // T_b_frd
        Eigen::Matrix3d rotation_matrix_b_frd;
        Eigen::Vector3d t_b_frd;
        t_b_frd << 0, 0, 0;
        rotation_matrix_b_frd << 0, 1, 0,
                                 0, 0, 1,
                                 1, 0, 0;
        T_b_frd = Eigen::Isometry3d::Identity();
        T_b_frd.linear() = rotation_matrix_b_frd;
        T_b_frd.translation() = t_b_frd;

        // 创建发布者（默认QoS，队列长度10）
        publisher_ = this->create_publisher<px4_msgs::msg::VehicleOdometry>(
            "/fmu/in/vehicle_visual_odometry", 10);

        // 创建订阅者：使用lambda表达式（无需std::placeholders::_1）
        subscriber_ = this->create_subscription<nav_msgs::msg::Odometry>(
            "/vins_fusion/odometry", 10,
            [this](const nav_msgs::msg::Odometry::SharedPtr msg) {
                this->odometry_callback(msg);
            });
    }

private:
    void odometry_callback(const nav_msgs::msg::Odometry::SharedPtr msg)
    {
        // 从SLAM位姿话题中提取T_w_b（对于/vins_fusion/odometry而言就是imu坐标系(body系)在重力对齐世界系下的位姿）
        Eigen::Quaterniond q_w_b(
            msg->pose.pose.orientation.w,
            msg->pose.pose.orientation.x,
            msg->pose.pose.orientation.y,
            msg->pose.pose.orientation.z
        );
        Eigen::Vector3d t_w_b(
            msg->pose.pose.position.x,
            msg->pose.pose.position.y,
            msg->pose.pose.position.z
        );

        Eigen::Isometry3d T_w_b = Eigen::Isometry3d::Identity();
        T_w_b.linear() = q_w_b.toRotationMatrix();
        T_w_b.translation() = t_w_b;

        // 坐标系变换：T_ned_frd = T_ned_w * T_w_b * T_b_frd
        Eigen::Isometry3d T_ned_frd = T_ned_w * T_w_b * T_b_frd;

        Eigen::Quaterniond q_ned_frd(T_ned_frd.linear());
        Eigen::Vector3d trans_ned_frd = T_ned_frd.translation();

        // 构造VehicleOdometry消息
        auto vo_msg = px4_msgs::msg::VehicleOdometry();

        // 把时间戳转为微秒单位，/fmu/in/vehicle_visual_odometry里的时间戳单位是微秒    
        std::uint64_t timestamp_us = static_cast<std::uint64_t>(msg->header.stamp.sec) * 1000000ULL +
                                static_cast<std::uint64_t>(msg->header.stamp.nanosec) / 1000ULL;
        vo_msg.timestamp = timestamp_us;
        vo_msg.timestamp_sample = timestamp_us;

        vo_msg.pose_frame = px4_msgs::msg::VehicleOdometry::POSE_FRAME_NED;
        vo_msg.velocity_frame = px4_msgs::msg::VehicleOdometry::VELOCITY_FRAME_NED;

        // 位置(xyz)
        vo_msg.position[0] = trans_ned_frd.x();
        vo_msg.position[1] = trans_ned_frd.y();
        vo_msg.position[2] = trans_ned_frd.z();

        // 四元数(w, x, y, z)
        vo_msg.q[0] = q_ned_frd.w();
        vo_msg.q[1] = q_ned_frd.x();
        vo_msg.q[2] = q_ned_frd.y();
        vo_msg.q[3] = q_ned_frd.z();

        // NaN值
        const double nan_val = std::numeric_limits<double>::quiet_NaN();

        vo_msg.velocity[0] = nan_val;
        vo_msg.velocity[1] = nan_val;
        vo_msg.velocity[2] = nan_val;

        vo_msg.angular_velocity[0] = nan_val;
        vo_msg.angular_velocity[1] = nan_val;
        vo_msg.angular_velocity[2] = nan_val;

        vo_msg.position_variance[0] = nan_val;
        vo_msg.position_variance[1] = nan_val;
        vo_msg.position_variance[2] = nan_val;

        vo_msg.orientation_variance[0] = nan_val;
        vo_msg.orientation_variance[1] = nan_val;
        vo_msg.orientation_variance[2] = nan_val;

        vo_msg.velocity_variance[0] = nan_val;
        vo_msg.velocity_variance[1] = nan_val;
        vo_msg.velocity_variance[2] = nan_val;

        vo_msg.reset_counter = 0;
        vo_msg.quality = 0;

        // 调试日志（每秒最多 1 次）
        RCLCPP_INFO_THROTTLE(this->get_logger(), *this->get_clock(), 1000,
            "\033[97m Publishing vehicle_visual_odometry: time=%llu x=%.3f y=%.3f z=%.3f \033[0m",
            static_cast<unsigned long long>(vo_msg.timestamp), vo_msg.position[0], vo_msg.position[1], vo_msg.position[2]);

        // 发布消息
        publisher_->publish(vo_msg);
    }

    rclcpp::Publisher<px4_msgs::msg::VehicleOdometry>::SharedPtr publisher_;
    rclcpp::Subscription<nav_msgs::msg::Odometry>::SharedPtr subscriber_;

    Eigen::Isometry3d T_ned_w;
    Eigen::Isometry3d T_b_frd;
};

int main(int argc, char *argv[])
{
    std::cout << "Starting slam_to_uxrce_dds ROS 2 node..." << std::endl;
    setvbuf(stdout, NULL, _IONBF, BUFSIZ);
    rclcpp::init(argc, argv);

    rclcpp::spin(std::make_shared<slam_to_uxrce_dds>());

    rclcpp::shutdown();
    return 0;
}

```




## 基于飞控IMU  

先对PX4飞控的imu数据的坐标系做下说明  

PX4内部使用IMU数据时，通常会把加速度计、陀螺仪数据转换到机体系FRD下。    
PX4的VehicleImu.msg中写到：  

```
float32[3] delta_angle
# delta angle about the FRD body frame XYZ-axis in rad over the integration time frame

float32[3] delta_velocity
# delta velocity in the FRD body frame XYZ-axis in m/s over the integration time frame
```


### mavros情形  
mavros在ROS端发出飞控imu对应的ROS话题时会自动把PX4内部FRD坐标系的imu数据转为FLU坐标系的imu数据，所以mavros发出的ROS话题如/mavros/imu/data和/mavros/imu/data_raw中的imu数据就是FLU系的，所以订阅mavros发出的飞控imu的ROS话题得到的vins位姿的body系是FLU系的，对应的世界系是符合东北天坐标系的，而且符合x轴方向和初始机头方向一致东北天坐标系（此时相机比如D435i不管是水平朝前安装还是带有一定俯仰角度安装都不影响，因为是以飞控imu为body系，当然要注意做好相机和imu的外参标定），而且在无人机水平放置时，初始的时候它们两个是基本重合的（初始的imu body系和重力对齐世界系），所以它的SLAM位姿里面的XYZ和四元数可以不用做任何处理直接赋值给/mavros/vision_pose/pose话题，之前所说的要确定的两个旋转矩阵$R_{w}^{\text{ned}}$和$R_{\text{frd}}^{\,b}$它们就都是单位阵了。           


结合实际的imu数据可以看看，下图是无人机正常平放的时候/mavros/imu/data_raw话题，z的加速度值是+g，说明/mavros/imu/data_raw话题对应的imu坐标系的z轴垂直朝上。  
![输入图片说明](picture/202604281132.png)

坐标系示意图如下图所示  
![输入图片说明](picture/202605241858.png)

顺带多说一下，基于mavros用T265时，且如下图这样安装在无人机上时，旋转矩阵$R_{w}^{\text{ned}}$和$R_{\text{frd}}^{\,b}$也同样都是单位阵，因为此时T265输出的ROS话题/camera/odom/sample中的位姿也正好就是标准的ENU世界系（x轴方向和初始机头方向一致）下的FLU body系位姿，初始位姿四元数x y z w是0 0 0 1，其对应的t265_to_mavros.cpp可以复用此时的vinsfusion_to_mavros.cpp，只需要改一下订阅的位姿话题即可。       
![输入图片说明](picture/202605241746.png)  

此时对应的vinsfusion_to_mavros.cpp如下（ROS1环境下），订阅vinsfusion发出的/vins_estimator/odometry位姿话题，把位姿取出不用做坐标系变换直接赋值给/mavros/vision_pose/pose话题并发布出来给mavros订阅。     
```
/**
在跑基于飞控imu的vinsfusion的时候用的，把vins输出的odom转为/mavros/vision_pose/pose发给mavros
 */

#include <ros/ros.h>
#include <geometry_msgs/PoseStamped.h>

#include <Eigen/Eigen>
#include <nav_msgs/Odometry.h>


Eigen::Vector3d pos_drone_vins;
Eigen::Quaterniond q_vins;



void vins_cb(const nav_msgs::Odometry::ConstPtr &msg)
{

        pos_drone_vins = Eigen::Vector3d(msg->pose.pose.position.x, msg->pose.pose.position.y, msg->pose.pose.position.z);

        q_vins = Eigen::Quaterniond(msg->pose.pose.orientation.w, msg->pose.pose.orientation.x, msg->pose.pose.orientation.y, msg->pose.pose.orientation.z);

}



int main(int argc, char **argv)
{
    ros::init(argc, argv, "vinsfusion_to_mavros");
    ros::NodeHandle nh;


    // 订阅vins估计位置
    ros::Subscriber vins_sub = nh.subscribe<nav_msgs::Odometry>("/vins_estimator/odometry", 100, vins_cb);

    ros::Publisher vision_pub = nh.advertise<geometry_msgs::PoseStamped>("/mavros/vision_pose/pose", 10);


    //the setpoint publishing rate MUST be faster than 2Hz
    ros::Rate rate(30.0);



    ros::Time last_request = ros::Time::now();

    while(ros::ok()){
    
        geometry_msgs::PoseStamped vision;

        vision.pose.position.x = pos_drone_vins[0];
        vision.pose.position.y = pos_drone_vins[1];
        vision.pose.position.z = pos_drone_vins[2];

        vision.pose.orientation.x = q_vins.x();
        vision.pose.orientation.y = q_vins.y();
        vision.pose.orientation.z = q_vins.z();
        vision.pose.orientation.w = q_vins.w();


        vision.header.stamp = ros::Time::now();
        vision_pub.publish(vision);


        ros::spinOnce();
        rate.sleep();
    }

    return 0;
}



```

### ROS2 uXRCE-DDS情形  

通过uXRCE-DDS发出的飞控imu的ROS2话题是/fmu/out/sensor_combined    

消息类型：px4_msgs/msg/SensorCombined.msg    
https://docs.px4.io/main/zh/msg_docs/SensorCombined  
![输入图片说明](picture/202610130731.png)
可以看到明确写了是FRD body frame，因为PX4内部的imu数据就是FRD坐标系的，uXRCE-DDS在桥接出来时不会做改动，所以通过uXRCE-DDS发出的飞控imu的ROS话题中的imu数据也就是FRD坐标系，这个和MAVROS是不同的，需要注意，MAVROS是把飞控中的imu数据转为FLU坐标系后再通过ROS话题发出来的。      

但需要注意vinsfusion原始订阅的是sensor_msgs/Imu.msg类型的ROS话题，所以还需要将px4_msgs/msg/SensorCombined.msg类型的/fmu/out/sensor_combined话题转为sensor_msgs/Imu.msg类型后再给vinsfusion订阅，这里说的转换只是话题类型的转换，不做坐标系和数据改动，或者直接改vinsfusion的IMU订阅也可以，这样应该可以减少一点点时延。  

此时需要做的坐标系转换如下图所示  
![输入图片说明](picture/202610151953.png)

所需要确定的两个旋转矩阵$R_{w}^{\text{ned}}$和$R_{\text{frd}}^{\,b}$对应的值如下  
$\begin{pmatrix} x_{\text{ned}} \\ y_{\text{ned}} \\ z_{\text{ned}} \end{pmatrix} = \overset{ \begin{array}{ccc} x_w & y_w & z_w \end{array} }{ \begin{pmatrix} 1 & 0 & 0 \\ 0 & -1 & 0 \\ 0 & 0 & -1 \end{pmatrix} }$

$\begin{pmatrix} x_{\text{b}} \\ y_{\text{b}} \\ z_{\text{b}} \end{pmatrix} = \overset{ \begin{array}{ccc} x_{\text{frd}} & y_{\text{frd}} & z_{\text{frd}} \end{array} }{ \begin{pmatrix} 1 & 0 & 0 \\ 0 & 1 & 0 \\ 0 & 0 & 1 \end{pmatrix} }$
```
Eigen::Isometry3d T_ned_w ,T_b_frd ;
Eigen::Matrix3d rotation_matrix_ned_w ,rotation_matrix_b_frd ;
Eigen::Vector3d t_ned_w ,t_b_frd ;

t_b_frd <<  0, 0, 0;
rotation_matrix_b_frd<<
1, 0, 0,
0, 1, 0,
0, 0, 1; 

T_b_flu.linear() = rotation_matrix_b_flu ;
T_b_flu.translation() = t_b_flu;

t_ned_w <<  0, 0, 0;
rotation_matrix_ned_w<<
1, 0, 0,
0, -1, 0,
0, 0, -1;

T_ned_w.linear() = rotation_matrix_ned_w ;
T_ned_w.translation() = t_ned_w;

```


完整的ROS2坐标系转换节点代码如下，相比于基于D435i的imu的uXRCE-DDS情形时的代码，就改动rotation_matrix_b_frd和rotation_matrix_ned_w这两处的旋转矩阵就可以了。代码功能还是一样，订阅vinsfusion发出的/vins_estimator/odometry位姿话题，并把其body系转为FRD body系，世界系转为x轴方向和初始机头方向一致的NED世界系，把坐标系转换后的位姿赋值给/fmu/in/vehicle_visual_odometry话题并发布出来，uXRCE-DDS会将/fmu/in/vehicle_visual_odometry话题桥接到PX4内的vehicle_visual_odometry uORB话题。   
```
#include <cstdint>
#include <cstdio>
#include <chrono>
#include <cmath>
#include <algorithm>
#include <iostream>
#include <memory>
#include <string>
#include <limits>  // 用于std::numeric_limits<double>::quiet_NaN()

#include <rclcpp/rclcpp.hpp>
#include <nav_msgs/msg/odometry.hpp>
#include <px4_msgs/msg/vehicle_odometry.hpp>
#include <Eigen/Dense>
#include <Eigen/Geometry>

using namespace std::chrono_literals;

class slam_to_uxrce_dds : public rclcpp::Node
{
public:
    slam_to_uxrce_dds() : Node("slam_to_uxrce_dds")
    {
        //w 重力对齐后的世界系  ned 北东地坐标系  frd 前右下坐标系  b body坐标系（相机系或imu坐标系）
        // T_ned_w
        Eigen::Matrix3d rotation_matrix_ned_w;
        Eigen::Vector3d t_ned_w;
        t_ned_w << 0, 0, 0;
        rotation_matrix_ned_w << 1, 0, 0,
                                 0, -1, 0,
                                 0, 0, -1;
        T_ned_w = Eigen::Isometry3d::Identity();
        T_ned_w.linear() = rotation_matrix_ned_w;
        T_ned_w.translation() = t_ned_w;

        // T_b_frd
        Eigen::Matrix3d rotation_matrix_b_frd;
        Eigen::Vector3d t_b_frd;
        t_b_frd << 0, 0, 0;
        rotation_matrix_b_frd << 1, 0, 0,
                                 0, 1, 0,
                                 0, 0, 1;
        T_b_frd = Eigen::Isometry3d::Identity();
        T_b_frd.linear() = rotation_matrix_b_frd;
        T_b_frd.translation() = t_b_frd;

        // 创建发布者（默认QoS，队列长度10）
        publisher_ = this->create_publisher<px4_msgs::msg::VehicleOdometry>(
            "/fmu/in/vehicle_visual_odometry", 10);

        // 创建订阅者：使用lambda表达式（无需std::placeholders::_1）
        subscriber_ = this->create_subscription<nav_msgs::msg::Odometry>(
            "/vins_fusion/odometry", 10,
            [this](const nav_msgs::msg::Odometry::SharedPtr msg) {
                this->odometry_callback(msg);
            });
    }

private:
    void odometry_callback(const nav_msgs::msg::Odometry::SharedPtr msg)
    {
        // 从SLAM位姿话题中提取T_w_b（对于/vins_fusion/odometry而言就是imu坐标系(body系)在重力对齐世界系下的位姿）
        Eigen::Quaterniond q_w_b(
            msg->pose.pose.orientation.w,
            msg->pose.pose.orientation.x,
            msg->pose.pose.orientation.y,
            msg->pose.pose.orientation.z
        );
        Eigen::Vector3d t_w_b(
            msg->pose.pose.position.x,
            msg->pose.pose.position.y,
            msg->pose.pose.position.z
        );

        Eigen::Isometry3d T_w_b = Eigen::Isometry3d::Identity();
        T_w_b.linear() = q_w_b.toRotationMatrix();
        T_w_b.translation() = t_w_b;

        // 坐标系变换：T_ned_frd = T_ned_w * T_w_b * T_b_frd
        Eigen::Isometry3d T_ned_frd = T_ned_w * T_w_b * T_b_frd;

        Eigen::Quaterniond q_ned_frd(T_ned_frd.linear());
        Eigen::Vector3d trans_ned_frd = T_ned_frd.translation();

        // 构造VehicleOdometry消息
        auto vo_msg = px4_msgs::msg::VehicleOdometry();

        // 把时间戳转为微秒单位，/fmu/in/vehicle_visual_odometry里的时间戳单位是微秒    
        std::uint64_t timestamp_us = static_cast<std::uint64_t>(msg->header.stamp.sec) * 1000000ULL +
                                static_cast<std::uint64_t>(msg->header.stamp.nanosec) / 1000ULL;
        vo_msg.timestamp = timestamp_us;
        vo_msg.timestamp_sample = timestamp_us;

        vo_msg.pose_frame = px4_msgs::msg::VehicleOdometry::POSE_FRAME_NED;
        vo_msg.velocity_frame = px4_msgs::msg::VehicleOdometry::VELOCITY_FRAME_NED;

        // 位置(xyz)
        vo_msg.position[0] = trans_ned_frd.x();
        vo_msg.position[1] = trans_ned_frd.y();
        vo_msg.position[2] = trans_ned_frd.z();

        // 四元数(w, x, y, z)
        vo_msg.q[0] = q_ned_frd.w();
        vo_msg.q[1] = q_ned_frd.x();
        vo_msg.q[2] = q_ned_frd.y();
        vo_msg.q[3] = q_ned_frd.z();

        // NaN值
        const double nan_val = std::numeric_limits<double>::quiet_NaN();

        vo_msg.velocity[0] = nan_val;
        vo_msg.velocity[1] = nan_val;
        vo_msg.velocity[2] = nan_val;

        vo_msg.angular_velocity[0] = nan_val;
        vo_msg.angular_velocity[1] = nan_val;
        vo_msg.angular_velocity[2] = nan_val;

        vo_msg.position_variance[0] = nan_val;
        vo_msg.position_variance[1] = nan_val;
        vo_msg.position_variance[2] = nan_val;

        vo_msg.orientation_variance[0] = nan_val;
        vo_msg.orientation_variance[1] = nan_val;
        vo_msg.orientation_variance[2] = nan_val;

        vo_msg.velocity_variance[0] = nan_val;
        vo_msg.velocity_variance[1] = nan_val;
        vo_msg.velocity_variance[2] = nan_val;

        vo_msg.reset_counter = 0;
        vo_msg.quality = 0;

        // 调试日志（每秒最多 1 次）
        RCLCPP_INFO_THROTTLE(this->get_logger(), *this->get_clock(), 1000,
            "\033[97m Publishing vehicle_visual_odometry: time=%llu x=%.3f y=%.3f z=%.3f \033[0m",
            static_cast<unsigned long long>(vo_msg.timestamp), vo_msg.position[0], vo_msg.position[1], vo_msg.position[2]);

        // 发布消息
        publisher_->publish(vo_msg);
    }

    rclcpp::Publisher<px4_msgs::msg::VehicleOdometry>::SharedPtr publisher_;
    rclcpp::Subscription<nav_msgs::msg::Odometry>::SharedPtr subscriber_;

    Eigen::Isometry3d T_ned_w;
    Eigen::Isometry3d T_b_frd;
};

int main(int argc, char *argv[])
{
    std::cout << "Starting slam_to_uxrce_dds ROS 2 node..." << std::endl;
    setvbuf(stdout, NULL, _IONBF, BUFSIZ);
    rclcpp::init(argc, argv);

    rclcpp::spin(std::make_shared<slam_to_uxrce_dds>());

    rclcpp::shutdown();
    return 0;
}


```


---

> 本文到这里其实就算结束了，SLAM位姿传给PX4前需要如何做坐标系变换就基本讲完了，在文章末尾我再单独增设一节解释下前面说到的，如果没有把SLAM位姿的body系转为无人机标准的FLU body系(mavros情形)或FRD body系(uXRCE-DDS情形)，极端下出现SLAM位姿的body系的x轴垂直于无人机四轴平面时会遇到的一些情况，包括万向节死锁等等。单独放前面讲怕影响大家阅读本文的主要内容，这里进一步详细解释会让大家更好理解为什么我建议自己先把SLAM位姿的body系转为无人机标准的FLU body系(mavros情形)或FRD body系(uXRCE-DDS情形)，以避免这些极端情况造成影响。

## body系的x轴垂直于无人机四轴平面时会遇到的一些情况详细说明
      
首先介绍一些欧拉角和万向节死锁的基本概念。     
一个刚体在三维空间中的姿态有3个旋转自由度。欧拉角通过三个有顺序的轴旋转，来表示这个姿态。欧拉角严格意义上包含12种轴顺序，包括ZXY,ZYX,YXZ,YZX,XYZ,XZY 6种Tait–Bryan顺序和XYX,XZX,YXY,YZY,ZXZ,ZYZ 6种Proper Euler顺序，这12种轴顺序又都可以分为内旋和外旋两种，所以一共是24种。    
下面也放上《视觉SLAM十四讲》P54里对欧拉角的描述，供大家参考。      
![输入图片说明](picture/202607052242.png)

无人机上最常见的顺序是`ZYX内旋`，无人机上一般用的也是ZYX内旋，**我们平常谈偏航，横滚和俯仰时一般是默认指通过ZYX内旋方式分离得到的三个欧拉角**，这个其实非常直观而且好理解，我来跟你梳理一下整个旋转过程。假设现在有一个世界系（重力对齐了的）和一个body系，它们原点是重合的，知道这个body系在世界系下的姿态四元数或者旋转矩阵，我们如何确定其欧拉角呢。  
我们可以这么一步步来，`我们可以先让两个坐标系的其中一个轴重合，再绕这个轴转动使得剩余两个轴重合即可（不光Tait–Bryan顺序的六种，Proper Euler顺序里的六种本质也是如此！）`。根据这个首先重合的轴的不同，就会有不同的顺序，产生不同的欧拉角。常见的是先让x轴重合，上面所说的ZYX就是这种，且是内旋的形式，内旋是指每次旋转是在上一次旋转之后的坐标系上进行旋转，而不是永远基于一个固定不变的参考坐标系旋转，内旋谈旋转角度时相对会更直观好理解一些。  
第一步，先把世界系绕其z轴旋转，使得世界系的x轴和body系的x轴的水平投影重合，这个旋转角度我们也可以称之为偏航，这个很好理解，这个第一次旋转后的世界系我这里写为`世界系′`，以和原始世界系做区分，这个时候body系的x轴和世界系′的x轴共处在一个垂直平面里呢，只需要往上或者往下转动世界系′x轴就可以使得世界系′的x轴和body系的x轴重合了，而且正好此时世界系′y轴还在水平面内，且与世界系′x轴垂直，那么就绕世界系′y轴转动就可以实现世界系′的x轴往上或者往下转动一定角度和body系的x轴重合了，这个垂直往上或者往下也正好符合俯仰角的概念，很好理解，这样我们使得世界系′的x轴和body系的x轴完全重合，这个第二次旋转后的世界系我这里写为`世界系′′`，之后不用改变世界系′′x轴方向了，只用转动世界系′′x轴，使得世界系′′的y轴和z轴与body系的y轴和z轴重合即可，因为都是右手系，只要世界系′′的y轴和body系的y轴重合了，世界系′′的z轴也自然是和body系的z轴重合的，两个轴都是呈90度夹角。绕x轴转动是横滚，也比较好理解，只是这个时候x轴可能不在水平面了。多插一嘴，对于Proper Euler顺序如XYX，则是先世界系绕世界系x轴旋转使得世界系y轴转到世界系x轴与body系x轴所处平面的垂直方向，然后世界系′绕y轴转动就可以使得世界系′的x轴和body系x轴重合，剩下就绕世界系′′的x轴使得世界系′′的y轴和z轴和body系的y轴和z轴重合，这里只是简单介绍一下让大家更好理解这两种欧拉角顺序，本文并不用它。            
看懂了上面也就可以很好理解为什么偏航一般就是body系的x轴的水平投影和重力对齐世界系的x轴的有向夹角了。  
通过ZYX内旋方式得到的三个欧拉角可以让我们非常直观地理解偏航、俯仰和横滚，当然我们平常谈偏航，横滚和俯仰时一般默认是指ZYX内旋的方式，如果有其他特殊情况，比如下面将会说到的body系的x轴垂直朝下时用ZYX内旋得到的偏航会出现万向节死锁，这个时候会改用ZXY内旋的方式得到偏航，这种用其他顺序方式时会单独写出说明。      

上述欧拉角的旋转过程可以借助下面网站进行直观地动态展示  
https://bale-deng.github.io/3d-rotation-tutorial/euler_angles/ 
![输入图片说明](picture/202610201007.png)

清楚了如何通过有顺序的轴旋转得到欧拉角之后，再看万向节死锁就很好理解了，万向节死锁时，yaw和roll无法独立、唯一地确定，但它们的某种组合仍然可以确定。当body系的x轴是垂直朝上或者垂直朝下时，此时body系的x轴在世界系的水平面上的投影就是一个点，如果按照上面的旋转顺序，我要让世界系的x轴和body系的x轴重合，我可以先偏航转任意角度，再俯仰转90度就可以了，看到没有，偏航角有无数种可能，无法确定。而最后的横滚的角度是由偏航决定的，偏航有无数种可能导致横滚有无数种可能，这也是为什么说万向节死锁时，yaw和roll无法独立、唯一地确定，但它们的某种组合仍然可以确定，而且body系x轴如果是垂直朝上，yaw和roll的差值可以确定，body系x轴如果是垂直朝下，可确定的组合则是yaw与roll的和。
如何避免这种情况呢，解决方法也很简单，body系的x轴是垂直朝上或者垂直朝下时，那就不选择先让世界系的x轴和body系的x轴重合，选择先让世界系的y轴和body系的y轴重合，body系的x轴是垂直朝上或者垂直朝下时，body系的y轴在水平面上是有投影的，而且就是在水平面内，我们可以先绕世界系z轴使得世界系y轴和body系y轴重合（注意不单单是和水平面投影重合了），这个时候的角度为偏航，因为body系的y轴就在水平面了，不需要再绕世界系′x轴进行垂直往下或者往下转了，因为世界系′y轴和body系y轴已经重合了，所以俯仰是0度，最后就是世界系′绕y轴转动使得世界系′x轴和z轴与body系的x轴和z轴重合，这种方法也可以称之为ZXY内旋。PX4也就是用这个方法避免万向节死锁的。 
我呢则是建议板载端做坐标系变换时把body系统一都先转为无人机标准的FLU body系(mavros情形)或FRD body系(uXRCE-DDS情形)，自然也包括了body系x轴垂直的这种情形，比如body系x轴垂直朝下的这种情形，以下面T265的例子为例，此时相当于我让其body系z轴作为FLU body系x轴，这样PX4端在基于ZYX内旋规则提取偏航时也不会存在万向节死锁了，避免了这个问题，**其本质和上面用的ZXY内旋方式避免万向节死锁是类似的，ZXY内旋方式是在body系x轴垂直时，就用body系y轴来获得偏航，本质都是body系x轴垂直没有水平投影时，那我就用有水平投影的轴来确定偏航**，更何况x轴垂直时，y轴和z轴都自然在水平面上。      



然后我们再以T265为例进行对body系的x轴垂直于无人机四轴平面的情况进行具体分析。  
无人机基于T265定位时，T265一般正朝机头方向安装，如下图所示，T265此时ROS层面的位姿的body系（即/camera/odom/sample话题对应的body系）的x轴正方向也是和机头方向一致，body系原点位于PCB板上两个摄像头正中间的位置(官方文档所说)，T265的ROS层面的位姿的世界系也是自动做了重力对齐的，其x轴正方向与T265初始body系x轴方向在水平面的投影方向一致，也即和初始机头方向一致。    
![输入图片说明](picture/202610181640.png)      
如果你把T265的俯仰往上或者往下转动(也即绕body系y轴转动)一定角度(小于90度)，虽然此时T265的ROS位姿的旋转会发生变化，但是由于偏航没有变，或者说body系x轴在世界系水平面上的投影方向没有变，而PX4只取SLAM位姿旋转里的偏航进行使用，所以对应的t265_to_mavros坐标系转换节点不用做任何改动依旧可以完成T265定点飞行。但如果你T265是俯仰往下转90度垂直朝下安装的，你如果还是用原始T265发出的位姿话题/camera/odom/sample，那就可能会碰到`万向节死锁`的问题了，但不仅限于此，`总体会遇到以下几种情况`：  
- 第一，此时body系的x轴是垂直于无人机四轴平面了，这个时候无人机实际偏航转动时，body系的x轴实际不会转动，在世界系水平面的投影也没有变化，`无法反映无人机偏航的转动情况`，但我们可以通过坐标系变换把body系变为标准的无人机的FLU坐标系，相当于T265垂直朝下时，我让其body系z轴作为FLU body系x轴，这么对于按照ZYX内旋规则解算出的偏航而言，就可以正常反映无人机的实际偏航转动了，或者改为用ZXY内旋的规则提取偏航也可以，它相当于用body系的y轴来反映无人机的实际偏航转动。    
- 第二，body系的x轴是垂直于无人机四轴平面时，大概率也会垂直于重力对齐世界系的XOY平面，也即和重力对齐世界系的Z轴`平行或者接近平行`。对于和重力对齐世界系的Z轴`完全平行`时的情况，就会出现`万向节死锁`情形了，按照ZYX内旋规则从位姿四元数中提取偏航角，会遇到`奇异性`，`偏航角无法被唯一确定`。对于和重力对齐世界系的Z轴`接近平行但不完全平行`时，此时虽然没有万向节死锁，但是此时位姿四元数按照ZYX内旋规则取出的偏航角可能对微小的姿态变动或姿态估计误差高度敏感，出现`数值不稳定`，而且提取出的偏航本身也不能反映实际的无人机偏航转动情况。我让其body系z轴作为FLU body系x轴，就可以解决`万向节死锁`和`数值不稳定`的情况，或者改为用ZXY内旋的规则提取偏航也同样可以。  

当然PX4内部在从SLAM位姿四元数提取偏航时，考虑到了这种情况，也有对应措施来避免万向节死锁，body系的x轴是垂直于无人机四轴平面时同时也垂直于世界系水平面时，PX4内部从四元数提取偏航实际就改用ZXY内旋的方式了，从而避免了ZYX内旋的方式可能造成的万向节死锁等问题，下面PX4的提取偏航的代码里明确写了`when there is more pitch than roll tilt to avoid gimbal lock.`。这些措施其实也一起避免了上面说到的数值不稳定，以及不能反映实际无人机偏航转动这些问题，因为改用ZXY内旋方式的本质和我让其body系z轴作为FLU body系x轴的操作是相通的。              
https://github.com/PX4/PX4-Autopilot/blob/main/src/lib/mathlib/math/Utilities.hpp
```
// We should use a 3-2-1 Tait-Bryan (yaw-pitch-roll) rotation sequence
// when there is more roll than pitch tilt and a 3-1-2 rotation sequence
// when there is more pitch than roll tilt to avoid gimbal lock.
template<typename T = float>
inline bool shouldUse321RotationSequence(const matrix::Dcm<T> &R)
{
	return fabsf(R(2, 0)) < fabsf(R(2, 1));
}

template<typename T = float>
inline float getEuler321Yaw(const matrix::Dcm<T> &R)
{
	return atan2f(R(1, 0), R(0, 0));
}

template<typename T = float>
inline float getEuler312Yaw(const matrix::Dcm<T> &R)
{
	return atan2f(-R(0, 1), R(1, 1));
}



template<typename T = float>
inline T getEulerYaw(const matrix::Dcm<T> &R)
{
	if (shouldUse321RotationSequence(R)) {
		return getEuler321Yaw(R);

	} else {
		return getEuler312Yaw(R);
	}
}
```

说明一下，当T265垂直朝下安装时，自己初始化时就会面临初始偏航可能随机的问题（也就是上面所说的数值不稳定），https://github.com/realsenseai/librealsense/blob/v2.53.1/doc/t265.md 里有写This does mean that the initial yaw can seem random when the device is started in a downward facing configuration，因为它此时body系x轴垂直朝下，初始世界系的x轴方向是由body系的x轴的水平投影决定的，所以就造成了世界系x轴方向的随机性，但它肯定会最终确定一个x轴方向，毕竟现实中多少有些误差有些倾斜，不会百分之百垂直，这些小倾斜就会决定x轴的投影方向，只是可能下次摆放时又向另一个方向倾斜多一些导致初始化出来的世界系x轴又朝另一个方向了，这就是它所说的随机，也是我们上面所说的数值不稳定，但每次肯定会确定出一个世界系x轴方向出来，确定下来之后就是稳定的了，位姿四元数都是稳定的，就算body系的x轴在后面无人机移动或者运动时变为百分之百的完全垂直了，四元数依旧是稳定准确的，可以准确表示当前body系在世界系下的姿态，因为ROS端的位姿是用四元数表示不用转为欧拉角，不影响我们上面在T265朝下情况下的分析，因为我们是传四元数给飞控，不是传欧拉角，但飞控内部基于这种body系x轴完全垂直朝下或接近垂直朝下的状态下的四元数按照ZYX内旋规则提取偏航时就可能会面临万向节死锁或者数值不稳定的问题，T265只是刚初始化时会面临一次这种情形，初始化完就没有影响了，因为后面都用四元数，而PX4飞控是时时刻刻面临着，只要某一刻的body系x轴完全垂直朝或接近垂直朝下下，它基于四元数按照ZYX内旋规则提取偏航都面临着万向节死锁或数值不稳定，当然PX4有对应措施避免这种情况，下面会具体讲。  

同时在这里补充一个旋转矩阵的基础知识    
假设旋转矩阵 $R$ 是body坐标系在世界系下的旋转，**矩阵的每一列表示对应body系坐标轴在世界系中的方向**：

$$
R =
\left[
\begin{array}{ccc}
R_{00} & R_{01} & R_{02} \\
R_{10} & R_{11} & R_{12} \\
R_{20} & R_{21} & R_{22}
\end{array}
\right]
$$

- 第一列 $[R_{00}, R_{10}, R_{20}]^T$：body系x轴在世界系中的方向。
- 第二列 $[R_{01}, R_{11}, R_{21}]^T$：body系y轴在世界系中的方向。
- 第三列 $[R_{02}, R_{12}, R_{22}]^T$：body系z轴在世界系中的方向。

**每列的三个元素依次表示对应body系对应坐标轴在世界系x、y、z方向上的分量**。例如，$R_{20}$ 表示body系x轴在世界系z方向上的分量， $R_{21}$ 表示body系y轴在世界系z方向上的分量，而 $R_{01}$、$R_{11}$ 则表示body系y轴在世界系水平面内的两个分量，可用于描述其水平投影方向。  
这里面所说的分量，就是一个带正负号的比例值，最大值是1，最小值是-1，比如 $R_{21}$的值的绝对值就是body系y轴在世界系z轴上的投影长度除以body系y轴本身长度的比例值。  
所以旋转矩阵的每一列都是单位向量，即向量模长为1，以第一列为例，满足$R_{01}^{2}+R_{11}^{2}+R_{21}^{2}=1$。 

基于上述代码以及旋转矩阵的基础知识，我们再来具体看下PX4从SLAM位姿四元数里提取偏航的逻辑，PX4内部在用getEulerYaw()从SLAM位姿四元数提取偏航时会先将四元数转换为旋转矩阵，并通过比较旋转矩阵中的$R_{20}$和$R_{21}$绝对值的大小来对应选择3-2-1或3-1-2旋转序列（3-2-1序列对应ZYX内旋规则，3-1-2序列对应ZXY内旋规则），对于body系x轴接近竖直这种情形，$|R_{20}|\approx1$，$|R_{21}|\approx0$，依据代码`return fabsf(R(2, 0)) < fabsf(R(2, 1))`，PX4会切换到3-1-2序列，而不会选择3-2-1序列（如果使用3-2-1序列就可能出现万向节死锁），也就是利用body系y轴的水平投影继续提取偏航（这和我们把body系先转为FLU(mavros情形)/FRD(uXRCE-DDS情形) body系的思路类似），从而避免这种情况下从四元数对应旋转矩阵中按3-2-1序列提取出的偏航可能出现的数值不稳定或者奇异性的问题。  
总结下PX4提取偏航时避免万向节死锁的逻辑，如果body系x轴在世界系z方向上的分量绝对值比body系y轴在世界系z方向上的分量绝对值小，可以简单理解为俯仰倾斜小于横滚倾斜时，就用body系x轴的水平投影提取偏航，具体来说就是基于body系x轴在世界系水平面上的投影相对于世界系x轴的有向夹角得到偏航，如果body系x轴在世界系z方向上的分量绝对值比body系y轴在世界系z方向上的分量绝对值大，可以简单理解为俯仰倾斜大于横滚倾斜时，就用body系y轴的水平投影提取偏航。当然body系的x轴和y轴相差了90度，PX4也考虑到了这点，用body系y轴水平投影的方位角当作偏航时会通过公式自动补偿了这90度，具体是在getEuler312Yaw()中，通过调换atan2f()的参数顺序，并对R(0, 1)取负号，也就是把`atan2f(R(1, 1), R(0, 1))`写成了`atan2f(-R(0, 1), R(1, 1))`，实现了将body系y轴水平投影的方位角减去90度的效果。        

虽然PX4有上述措施避免了万向节死锁、数值不稳定等相关问题，但是我个人还是习惯自己就提前把SLAM位姿的body系转换好，转为标准的FLU body系(mavros情形)或FRD body系(uXRCE-DDS情形)，让PX4收到符合实际无人机机体的FRD body系，避免造成一些不必要的麻烦。   
