
> 我为什么要写这篇文章呢，因为在基于vinsfusion实现PX4的自主定位时，vinsfusion输出的位姿坐标系需要严格确认清楚，然后再经过对应坐标系变换后发给飞控才可以实现PX4无人机的vins定点飞行，所以专门写一篇来详细讲清楚vinsfusion输出位姿的重力对齐世界系的x轴方向的确定，因为重力对齐世界系z轴自然是确定好的，但是x轴朝向是可以不一样的，当然世界系x轴的确定在几年前飞vins定点的时候就可以确定了，当时呢是通过移动时输出位姿的变化情况就可以简单确定世界系x轴的朝向，现在是从vinsfusion的代码和原理的角度讲清楚为什么是这样，从是什么到为什么，表面上只有一字之差，但实际背后知识量的差异是巨大的，就像冰山之上和冰山之下的差别。SLAM的初始化部分我也认为是最能考察一个人SLAM基础的地方，所以把初始化部分真正弄懂也是很有必要的。       


# vinsfusion初始化中重力对齐世界系的x轴朝向分析 
因为需要有IMU才能对世界系做重力对齐，所以我们分析双目IMU情形和单目IMU情形即可。   

首先是重力向量的估计，在此基础上是重力对齐后世界系x轴的确定。   

双目IMU初始化时和单目IMU初始化时，得到重力向量的方法不同，双目IMU初始化时直接对初始静止时初始化滑窗里的第0帧(在滑窗内的frame_count为0，实际就是第一张图)之前的IMU加速度数据求平均就可以得到重力向量，单目IMU初始化时通过移动时图像的SFM和IMU预积分进行对齐求解出重力向量。得到重力向量后再基于重力向量得到重力对齐世界(g2R函数)，说下基于重力向量得到重力对齐世界系的基本原理，首先我们通过前面的方法得到了重力向量在IMU坐标系下的值，同时我们也可以知道重力向量在重力对齐的世界系下的值(0,0,g)，基于此我们可以得到IMU坐标系和重力对齐世界系的相对旋转，从而得到初步的重力对齐世界系。再参考各自对应的IMU坐标系的x轴的水平面投影，来确定重力对齐世界系的x轴方向，进而得到最终的重力对齐世界系。  

我们先说结论：  
双目IMU时，首先按照最短路径旋转，把初始时刻IMU坐标系的z轴旋转至垂直朝上，此时旋转后的IMU坐标系可以认为是初始的重力对齐世界系，但还不是最终的重力对齐世界系，这个时候初始的重力对齐世界系的x轴肯定在水平面，但是原始IMU的x轴在水平面肯定也有一个水平投影，这个水平投影和初始的重力对齐世界系的x轴一般不会重合，会有一定角度，再把初始的重力对齐世界系绕z轴旋转，使得初始的重力对齐世界系的x轴和原始IMU的x轴的水平投影重合，此时的重力对齐世界系就作为最终的重力对齐世界系，也就是说重力对齐世界系的x轴方向是由初始时刻IMU的x轴的水平投影方向决定的，所以初始时刻的IMU坐标系在重力对齐世界系下的位姿的偏航是0。    

单目IMU时，初始化后世界系的x​轴也满足和对应IMU坐标系的x轴的水平投影重合，但需要注意的是参照的是初始化成功时当前滑窗中的第0帧图像对应的IMU坐标系x轴的水平投影，不是初始化成功的当前最新帧，也不一定是程序运行以来的第一帧。也就是初始化成功时滑窗内第0帧图像对应的IMU坐标系在重力对齐世界系下的位姿的偏航是0，但是这个初始化成功时的滑窗内的第0帧图像对应的imu坐标系在重力对齐世界系下的位姿(即偏航正好为0时的位姿)并不会通过/vins_estimator/odometry话题发出来，因为/vins_estimator/odometry话题永远发布的滑窗内最后一帧对应的IMU坐标系在世界系下的位姿，而且是初始化完成之后才开始发布。  
这里解释一点，如何知道滑窗第0帧图像对应的imu坐标系？单目IMU初始化开始时的求解(包括重力向量g)都是在滑窗第0帧相机系下求解的，第0帧图像对应的imu坐标系可以靠标定好的相机IMU外参获得，不用去读取同时刻的IMU数据来获取。        

   

下图展示的是基于D435i的IMU跑双目IMU的vinsfusion时，重力对齐的世界系和初始时刻的D435i的IMU坐标系的关系。  
![输入图片说明](picture/202607031305.png)

vinsfusion代码整体流程图（包含前端+后端，不含回环和GPS融合），里面包括初始化流程图  
结合源码看会更清晰，其实代码不长。  

![输入图片说明](picture/%E6%8A%80%E6%9C%AF%E7%BB%93%E6%9E%84%E5%9B%BE202609061040.jpg)


重力向量的估计和重力对齐世界系的x轴的确定这些都是在初始化中完成的，一句话说清楚vinsfusion初始化的实质呢，就是集满一个滑窗的数据，同时计算出可以让这个滑窗正常循环滑动下去的初始条件值，初始化就完成了，然后就不断进来新数据，剔除旧数据，滑窗开始滑动，这么循环下去，初始化就是给滑窗开始循环滑动做好准备。  
所以vinsfusion不管是单目IMU初始化时间还是双目IMU初始化时间，实际就是集满一个滑窗数据的耗时左右，根据送入后端的图像帧率的不同也就1-2秒左右。    

下面是对vinfusion双目IMU初始化情形和单目IMU初始化情形时重力向量估计及重力对齐世界系的x轴的朝向的详细分析，深入vinsfuion初始化的原理与代码，不光讲清楚是什么，还讲清楚为什么。  
篇幅较长，目录结构如下  

- 双目IMU情形
  - 重力向量估计
  - 重力对齐世界系的确定
    - 一些解释说明
      - 1.关于为什么两个向量的角度可以写成旋转矩阵
      - 2.为什么yaw正好对应旋转前后x轴在水平面投影的夹角
      - 3.为什么顺序是yaw → pitch → roll
      - 4.为什么计算这两个向量的旋转就是IMU坐标系和重力对齐世界系之间的旋转
      - 5.如果第0帧IMU的x轴完全垂直，和重力平行，会怎么样
    - D435i例子分析
    - 最短路径旋转后偏航不为0的例子
  - 总结
- 单目IMU情形  
    - 为什么vinsfusion把陀螺仪零偏bg单独先求解，而不是和各帧速度v、重力向量g、尺度s一起求解 
    - 为什么vinsfusion单目IMU初始化时没有估计加速度计零偏  
  - 陀螺仪零偏bg的求解
  - 重力向量和世界系的确定
    - 一、重力向量粗估计(3自由度)：LinearAlignment
      - 关于为什么靠IMU预积分结果和SFM结果对齐可以恢复重力g  
      - 为什么构建线性最小二乘时有了位置残差还弄个速度残差  
    - 二、重力进一步优化(2自由度)（联合速度与尺度）：RefineGravity
      - 为什么需要 RefineGravity
      - RefineGravity步骤
      - RefineGravity重新构建的线性方程组和LinearAlignment中构建的线性方程组的区别
      - 关于为什么LinearAlignment里面是直接求一次闭式解而RefineGravity却要迭代求多次闭式解
    - 三、确定重力对齐世界系并将滑窗里各帧的位置，速度，姿态都转到重力对齐世界系下
  - 总结
- 参考资料
  

同时说明下，阅读下面内容需要有IMU预积分的基础。  

## 双目IMU情形  
双目IMU的vinsfusion输出的位姿（/vins_estimator/odometry话题）就是imu系在重力对齐世界系下的位姿，这个重力对齐的世界系指初始IMU坐标系做重力对齐后的坐标系，做重力对齐就是把Z轴旋转至垂直朝上，x和原来x轴在水平面的投影方向一致，这个是和ORBSLAM3的一个小区别，如果是ORBSLAM3的重力对齐，D435i朝下时，俯仰倾斜得多一些或者横滚倾斜的多一些，重力对齐后的x轴朝向可能是不一样的，因为ORBSLAM3重力对齐时，只考虑Z轴最小角度转到垂直朝上，转成什么样就是什么样，没有考虑x轴朝向，会导致x轴朝向因为D435i朝下的倾斜情况不同有一定随机性，而跑vins-fusion时，D435i垂直朝下我专门测试了下，俯仰倾斜得多一些或者横滚倾斜的多一些，重力对齐后的x轴朝向都是一致的，都是和原先的x轴方向一致。    

双目IMU静止初始化时，可以认为是做了个不改变imu坐标系x轴水平投影的情况下的重力对齐，确定的初始世界系。    

下图是vinsfusion双目IMU初始化的代码流程图  
![输入图片说明](picture/202609061750.PNG)

### 重力向量估计
VINS-Fusion 双目 IMU 初始化时，系统通过 initFirstIMUPose() 对初始 IMU 加速度求平均（一般是初始滑窗第0帧图像之前的imu数据），得到重力向量，这个相对于单目IMU初始化求重力向量而言比较简单。 

我们首先对initFirstIMUPose()所用的IMU数据的范围做个分析 

在initFirstIMUPose()之前运行的getIMUInterval(prevTime, curTime, accVector, gyrVector);使用哪个时间段的imu数据求平均。     
Estimator::processMeasurements()函数内  
```
            curTime = feature.first + td; 

            ...

            if(USE_IMU)
                getIMUInterval(prevTime, curTime, accVector, gyrVector);

            featureBuf.pop();
            mBuf.unlock();

            if(USE_IMU)
            {
                if(!initFirstPoseFlag)
                    initFirstIMUPose(accVector);

            ...

          prevTime = curTime;
```

prevTime和curTime的初始值在Estimator::clearState()函数里有给      
```
    prevTime = -1;
    curTime = 0;
```

getIMUInterval函数内容如下   
```
bool Estimator::getIMUInterval(double t0, double t1, vector<pair<double, Eigen::Vector3d>> &accVector, 
                                vector<pair<double, Eigen::Vector3d>> &gyrVector)
{
    if(accBuf.empty())
    {
        printf("not receive imu\n");
        return false;
    }
    //printf("get imu from %f %f\n", t0, t1);
    //printf("imu fornt time %f   imu end time %f\n", accBuf.front().first, accBuf.back().first);
    if(t1 <= accBuf.back().first)
    {
        while (accBuf.front().first <= t0)
        {
            accBuf.pop();
            gyrBuf.pop();
        }
        while (accBuf.front().first < t1)
        {
            accVector.push_back(accBuf.front());
            accBuf.pop();
            gyrVector.push_back(gyrBuf.front());
            gyrBuf.pop();
        }
        accVector.push_back(accBuf.front());
        gyrVector.push_back(gyrBuf.front());
    }
    else
    {
        printf("wait for imu\n");
        return false;
    }
    return true;
}
```
getIMUInterval函数的流程可以总结为如下
```
1. 检查是否收到 IMU
2. 检查最新 IMU 时间是否已经到达 t1
3. 丢弃 timestamp <= t0 的旧 IMU 数据
4. 取出 timestamp < t1 的所有 IMU 数据
5. 再取出但不删除第一个 timestamp >= t1 的数据
6. 将加速度和角速度按时间一一对应地输出
7. 返回成功
```
第一次运行getIMUInterval(prevTime, curTime, accVector, gyrVector);时，prevTime值为-1，curTime值为feature.first + td，也就是第0帧图像的时间戳+td，td是来自双目IMU联合标定时算出的相机和IMU的时间戳的差值，对于D435i的话可能就1-3毫秒左右，prevTime只有prevTime = curTime;这一个赋值来源，没有其他赋值来源，这个通过vscode在vinsfusion代码里搜索可以确定。  
所以getIMUInterval实际取的就是时间戳在 -1 到 第0帧图像的时间戳+td 这段时间里的IMU数据，同时还会取一帧时间戳大于等于 第0帧图像的时间戳+td 的IMU数据，这是最严谨准确的说法，initFirstIMUPose()所用的IMU数据也即是这个范围，在文章开头以及文章其他部分所说的 双目IMU初始化计算重力向量时用的是第0帧图像之前的imu数据的加速度求平均 是一种方便大家理解的简单说法，这种描述忽视了 td 以及 一帧时间戳大于等于第0帧图像的时间戳+td的IMU数据，会略微不严谨，但是完全严谨描述可能会略微繁琐，而且可能让人不好短时间内理解，所以为了方便描述在文章后面还会使用这种简单说法，这里特地说明一下。    


initFirstIMUPose()原本的作用是给processIMU()里面的IMU 在世界系下的状态传播(中值积分)提供这个世界系的，严格意义上initFirstIMUPose()不在初始化函数里，但是双目IMU情况下，initFirstIMUPose()就是唯一确定重力向量的地方了，不像单目IMU时，虽然最开始同样有initFirstIMUPose()，但是重力向量在初始化阶段会被再次计算求解，不是用的initFirstIMUPose()函数得出的重力向量。  
processIMU()主要就做了两件事，IMU预积分，然后基于IMU预积分，用中值积分法对当前帧状态P/V/R做前向传播(IMU预积分内部是用的中值积分)，也就是把IMU预积分的值再积分得到世界系下的姿态速度位置，为后续视觉处理和非线性优化提供初值。 这个做前向传播时需要有世界系，单纯IMU预积分和世界系无关，所以在processIMU()函数之前有个initFirstIMUPose(accVector)函数做一个初步的重力向量的确定。

Estimator::processIMU() 的核心作用是：处理一段 IMU 测量，并同时完成两件事：  
    把 IMU 数据加入当前图像帧对应的 IMU 预积分对象，供后端非线性优化使用；  
    使用中值积分方法，实时传播当前状态的姿态 Rs、位置 Ps 和速度 Vs，作为当前帧的初始估计。  

可以把它理解为：相机帧之间不断到来的 IMU 数据，一方面被保存并预积分，另一方面被即时积分成位姿。  
VINS-Fusion/blob/master/vins_estimator/src/estimator/estimator.cpp  
```
void Estimator::processIMU(double t, double dt, const Vector3d &linear_acceleration, const Vector3d &angular_velocity)
{
    if (!first_imu)
    {
        first_imu = true;
        acc_0 = linear_acceleration;
        gyr_0 = angular_velocity;
    }

    if (!pre_integrations[frame_count])
    {
        pre_integrations[frame_count] = new IntegrationBase{acc_0, gyr_0, Bas[frame_count], Bgs[frame_count]};
    }
    if (frame_count != 0)
    {
        pre_integrations[frame_count]->push_back(dt, linear_acceleration, angular_velocity);
        //if(solver_flag != NON_LINEAR)
            tmp_pre_integration->push_back(dt, linear_acceleration, angular_velocity);

        dt_buf[frame_count].push_back(dt);
        linear_acceleration_buf[frame_count].push_back(linear_acceleration);
        angular_velocity_buf[frame_count].push_back(angular_velocity);

        int j = frame_count;         
        Vector3d un_acc_0 = Rs[j] * (acc_0 - Bas[j]) - g;                // ← 这里用到 Rs[0]
        Vector3d un_gyr = 0.5 * (gyr_0 + angular_velocity) - Bgs[j];
        Rs[j] *= Utility::deltaQ(un_gyr * dt).toRotationMatrix();        // ← 旋转累积
        Vector3d un_acc_1 = Rs[j] * (linear_acceleration - Bas[j]) - g;  //把 IMU 系下的加速度通过 Rs[j] 转到世界系，再减去重力 g 才能得到真正的运动加速度，如果 Rs[0] 没有正确初始化，减去的"重力"方向就是错的，后续的 Ps、Vs 状态传播全部偏离。
        Vector3d un_acc = 0.5 * (un_acc_0 + un_acc_1);
        Ps[j] += dt * Vs[j] + 0.5 * dt * dt * un_acc;                    // ← 位置传播
        Vs[j] += dt * un_acc;                                            // ← 速度传播
    }
    acc_0 = linear_acceleration;
    gyr_0 = angular_velocity; 
}

```

这个函数里的前向传播，应该不光说是初始化没有完成时有一个基本的积分结果，初始化完成后，它应该也是作为后端优化的位姿初始值，这样子，vins后端优化的位姿初值来自于IMU积分（没有IMU时就用PNP获取初值）。双目IMU初始化时候的位姿初值是PNP得到的，不是用的processIMU给的IMU积分初值，这个可以看双目IMU初始化代码。单目IMU联合初始化时主要部分没有那样的迭代优化，尺度，重力都是线性最小二乘求解的，不用什么位姿初值。  
/vins_estimator/imu_propagate话题里的位姿实质可以认为是还没有优化的位姿初值(当然它是IMU数据的频率，不是图像帧的频率，实际优化是优化的图像帧位姿，但是图像帧位姿初始值来自于这里面)，通过IMU积分得到，所以比较快，延时低。  


而且中值积分这段代码和fastPredictIMU里面的是一样的，这两个都是累积积分得到世界系下的位姿。    
```
void Estimator::fastPredictIMU(double t, Eigen::Vector3d linear_acceleration, Eigen::Vector3d angular_velocity)
{
    double dt = t - latest_time;
    latest_time = t;
    Eigen::Vector3d un_acc_0 = latest_Q * (latest_acc_0 - latest_Ba) - g;
    Eigen::Vector3d un_gyr = 0.5 * (latest_gyr_0 + angular_velocity) - latest_Bg;
    latest_Q = latest_Q * Utility::deltaQ(un_gyr * dt);
    Eigen::Vector3d un_acc_1 = latest_Q * (linear_acceleration - latest_Ba) - g;
    Eigen::Vector3d un_acc = 0.5 * (un_acc_0 + un_acc_1);
    latest_P = latest_P + dt * latest_V + 0.5 * dt * dt * un_acc;
    latest_V = latest_V + dt * un_acc;
    latest_acc_0 = linear_acceleration;
    latest_gyr_0 = angular_velocity;
}
```


latest_Q的初始值来自于latest_Q = Rs[frame_count];
```
void Estimator::updateLatestStates()
{
    mPropagate.lock();
    latest_time = Headers[frame_count] + td;
    latest_P = Ps[frame_count];
    latest_Q = Rs[frame_count];
    latest_V = Vs[frame_count];
    latest_Ba = Bas[frame_count];
    latest_Bg = Bgs[frame_count];
    latest_acc_0 = acc_0;
    latest_gyr_0 = gyr_0;
    mBuf.lock();
    queue<pair<double, Eigen::Vector3d>> tmp_accBuf = accBuf;
    queue<pair<double, Eigen::Vector3d>> tmp_gyrBuf = gyrBuf;
    mBuf.unlock();
    while(!tmp_accBuf.empty())
    {
        double t = tmp_accBuf.front().first;
        Eigen::Vector3d acc = tmp_accBuf.front().second;
        Eigen::Vector3d gyr = tmp_gyrBuf.front().second;
        fastPredictIMU(t, acc, gyr);
        tmp_accBuf.pop();
        tmp_gyrBuf.pop();
    }
    mPropagate.unlock();
}
```




这里需要把 IMU 系下的加速度通过 Rs[j] 转到世界系,再减去重力 g 才能得到真正的运动加速度。如果 Rs[0] 没有正确初始化(比如默认是单位阵 I),那么减去的"重力"方向就是错的，后续的 Ps、Vs 状态传播全部偏离，滑窗优化的初值很差，可能不收敛。  

所以VINS-Fusion 双目 IMU 初始化中，重力向量的估计方式是：用启动时一段 IMU 加速度均值近似为重力在 body 系下的投影，通过 Utility::g2R 构造初始旋转使世界系 z 轴对齐重力方向，消除 yaw 后作为 Rs[0]。重力大小也就是模长由 yaml 文件中的 g_norm 决定，不做估计，默认是9.805，可以自己根据实际情况修改。后续通过非线性优化中 IMU factor 对姿态的约束，隐式优化重力方向（即修正 roll/pitch），隐式优化重力方向的意思不是优化 g 本身（g本身不作为优化变量），而是优化 R，让 R 下看到的重力方向更合理。     


在 VINS-Fusion 的双目+IMU 模式下，frame_count 在 INITIAL 阶段是按图像帧无条件递增的；双目本身在静止时仍能三角化，PnP 也能解算；IMU 激励不足的检查在双目分支不会触发，且即便触发也只是 warning。所以滑窗会被填满，solver_flag 会切换到 NON_LINEAR，然后pubOdometry函数会开始发布位姿话题/vins_estimator/odometry，pubOdometry函数内有判断，当solver_flag是NON_LINEAR时才会发布位姿话题，而且发布的是滑窗里最后一帧的位姿，```odometry.pose.pose.position.x = estimator.Ps[WINDOW_SIZE].x();```，这也硬性要求了滑窗需要填满，所以初始化阶段是不会发布位姿话题/vins_estimator/odometry的，这个对单目IMU初始化也是的，单目IMU初始化阶段也是不会发布位姿话题/vins_estimator/odometry的。对于/vins_estimator/imu_propagate话题也是初始化完成才会发布，因为Estimator::inputIMU函数里加了if (solver_flag == NON_LINEAR)的条件才调用fastPredictIMU和pubLatestOdometry函数。    
从代码层面看（如下），双目 + IMU 模式下，即使相机和 IMU 一直静止，VINS-Fusion 也会完成初始化（即 solver_flag 从 INITIAL 切换到 NON_LINEAR）  
/vins_estimator/src/estimator/estimator.cpp    
```
        // stereo + IMU initilization
if(STEREO && USE_IMU)  // 当为双目相机且启用IMU时进入
{
    // 步骤1: 利用双目特性,通过PnP直接求解当前帧位姿
    // 由于双目可以直接三角化得到带尺度的3D点,所以每来一帧就能PnP求解
    f_manager.initFramePoseByPnP(frame_count, Ps, Rs, tic, ric);
    
    // 步骤2: 三角化滑窗内的特征点
    // 双目可以利用左右目几何关系得到特征点深度
    f_manager.triangulate(frame_count, Ps, Rs, tic, ric);
    
    if (frame_count == WINDOW_SIZE)  // 窗口填满后,执行视觉-IMU对齐
    {
        // 步骤3: 将滑窗内估计好的位姿(Ps, Rs)赋值给 all_image_frame
        map<double, ImageFrame>::iterator frame_it;
        int i = 0;
        for (frame_it = all_image_frame.begin(); frame_it != all_image_frame.end(); frame_it++)
        {
            frame_it->second.R = Rs[i];   // 旋转(从世界系到IMU系,实际是 Rwb)
            frame_it->second.T = Ps[i];   // 平移(世界系下IMU的位置)
            i++;
        }
        
        // 步骤4: 求陀螺仪偏置 Bgs
        solveGyroscopeBias(all_image_frame, Bgs);
        
        // 步骤5: 用新求的陀螺仪偏置重新传播IMU预积分
        // 加速度偏置仍设为零(相比陀螺仪,加速度偏置的影响较小,留给后端优化处理)
        for (int i = 0; i <= WINDOW_SIZE; i++)
        {
            pre_integrations[i]->repropagate(Vector3d::Zero(), Bgs[i]);
        }
        
        // 步骤6: 完整的非线性优化
        optimization();
        updateLatestStates();        // 更新最新状态
        solver_flag = NON_LINEAR;    // 切换到正常运行状态，不再是INITIAL状态(初始化状态)
        slideWindow();               // 滑动窗口
        ROS_INFO("Initialization finish!");
    }
}
```

这里可以看到，双目IMU静止初始化时，集满一个滑窗的数据（11帧），也是先求解陀螺仪零偏，solveGyroscopeBias(all_image_frame, Bgs);这个时候图像端的旋转为0呀，IMU预积分旋转确实就会和图像旋转可能有个差值。 

vinsfusion双目IMU初始化的代码或许是考虑到了双目IMU移动初始化的情况了的，可能因为如此所以写成这样(个人推测)，可能vinsfusion追求在线初始化，不过initFirstIMUPose函数求解重力时可能需要静止，但initFirstIMUPose所采集的IMU数据时间很短，大概就是两相邻图像帧之间的时长这种量级，可能也影响不大，一般情况下我们双目IMU还是静止初始化的，或者vinsfusion刚开始启动时，设备一般是静止放在地面上的。如果是双目IMU静止初始化，求陀螺仪零偏应该更简单，就把陀螺仪的角速度数据累加起来求平均就可以了，但vinsfusion不是这么处理的。  

加速度计偏置在双目IMU初始化时和单目IMU初始化时一样不做估计，因为较难在短时间内估计而且影响不是很大，详细见后面单目IMU初始化阶段的分析。      

以10hz图像送入后端进行优化，发布10hz的/vins_estimator/odometry位姿话题，基本静置一秒左右双目IMU初始化就完成了，当然不静置，移动的情况也是一秒左右就初始化完成了。也就是填满了一个滑窗之后就开始真正的滑动窗口了。  

还有注意代码里是先pnp再三角化，那么对于第一对双目图像，都没有三角化出地图点，怎么pnp呢，这个已经在initFramePoseByPnP函数里考虑到了，initFramePoseByPnP函数里有个```if(frameCnt > 0) ```的判断，所以对于第一对双目帧，实际上是先执行的三角化，pnp直接跳过了，到第二对双目图像来时，frameCnt为1了，此时已经有地图点了，是可以先pnp再三角化了的。  



### 重力对齐世界系的确定


VINS-Fusion 双目 IMU 初始化时，初始世界系方向由 Estimator::initFirstIMUPose() 确定：它对第一段 IMU 加速度求平均（一般是第0帧图像之前的imu数据），通过 Utility::g2R() 将该平均加速度方向对齐到世界系 z 轴，从而确定 roll/pitch；由于 yaw 不可观，再将 yaw 人为置零，也就是让初始时刻IMU坐标系在重力对齐世界系下的位姿的偏航是0，所以重力对齐世界系的x轴方向是和初始时刻IMU的x轴的水平投影方向一致。后续 initFramePoseByPnP()、triangulate()、solveGyroscopeBias() 和 optimization() 都是在这个世界系下进行的。  
VINS-Fusion/vins_estimator/src/estimator/estimator.cpp  
 ```
void Estimator::initFirstIMUPose(vector<pair<double, Eigen::Vector3d>> &accVector)
{
    printf("init first imu pose\n");
    initFirstPoseFlag = true;
    //return;
    Eigen::Vector3d averAcc(0, 0, 0);
    int n = (int)accVector.size();
    for(size_t i = 0; i < accVector.size(); i++)
    {
        averAcc = averAcc + accVector[i].second;
    }
    averAcc = averAcc / n;
    printf("averge acc %f %f %f\n", averAcc.x(), averAcc.y(), averAcc.z());
    Matrix3d R0 = Utility::g2R(averAcc);
    double yaw = Utility::R2ypr(R0).x();
    R0 = Utility::ypr2R(Eigen::Vector3d{-yaw, 0, 0}) * R0;
    Rs[0] = R0;
    cout << "init R0 " << endl << Rs[0] << endl;
    //Vs[0] = Vector3d(5, 0, 0);
}
```
initFirstIMUPose函数中用到的Utility::g2R函数实现如下  
VINS-Fusion/vins_estimator/src/utility/utility.cpp
```
Eigen::Matrix3d Utility::g2R(const Eigen::Vector3d &g)
{
    Eigen::Matrix3d R0;

    Eigen::Vector3d ng1 = g.normalized();
    Eigen::Vector3d ng2{0, 0, 1.0};

    R0 = Eigen::Quaterniond::FromTwoVectors(ng1, ng2).toRotationMatrix();

    double yaw = Utility::R2ypr(R0).x();

    R0 = Utility::ypr2R(Eigen::Vector3d{-yaw, 0, 0}) * R0;

    return R0;
}
```

#### 一些解释说明  

##### 1.关于为什么两个向量的角度可以写成旋转矩阵  

两个向量之间的夹角确实只是一个标量   

但在三维空间中，由一个向量旋转到另一个向量，仅仅知道转了多少度（Angle）是不够的，你还需要知道是绕着哪根轴（Axis）转的。在三维空间，你只说一个角度，那这个向量可以往任意方向转动这个角度，是没法确定另一个向量的。   

为什么两个向量的对齐可以写成一个旋转矩阵？

在 3维空间中，任意两个不平行的向量 $v_1$ 和 $v_2$ 可以决定一个平面。要想用最短的路径把 $v_1$ 拨动到与 $v_2$ 重合，我们需要：
*   **旋转轴 (Axis) $\vec{u}$**：这个轴必须同时垂直于 $v_1$ 和 $v_2$，在数学上可以通过两个向量的**叉乘**得到：$\vec{u} = \frac{v_1 \times v_2}{||v_1 \times v_2||}$。
*   **旋转角 (Angle) $\theta$**：可以通过两个向量的**点乘**得到：$\theta = \arccos(\frac{v_1 \cdot v_2}{||v_1|| ||v_2||})$。

有了 **旋转轴 $\vec{u}$** 和 **旋转角 $\theta$**（这就是经典的轴角表示法 Axis-Angle），它就在三维空间中完全定义了一个确定的旋转。这个旋转自然可以被转化为四元数（Quaternion）或者 $3 \times 3$ 的旋转矩阵（Rotation Matrix）。

Eigen 内部正是利用叉乘和点乘，自动构造出了这个旋转矩阵。

对于坐标系，这个旋转轴的坐标系自然是和两个向量对应的坐标系一致，而旋转矩阵理论上有两种写法，Rab或者Rba，但```Eigen::Quaterniond::FromTwoVectors(ng1, ng2).toRotationMatrix()```应该明确了顺序。R0 满足一个等式：R0 * ng1 = [0, 0, 1]。    

这里的 ng1 是一个3 * 1的列向量，受限于矩阵乘法的维度匹配规则，只能左乘旋转矩阵。


这个转轴肯定在水平面上。只要转动引起了x轴水平面投影的变化，那yaw肯定不为0。  

`FromTwoVectors(ng1, ng2)` 给出的是把 ng1 转到 ng2 的**最小角度旋转**，旋转轴为

$$
a = ng1 \times ng2,\qquad ng2=(0,0,1)
$$

这个轴垂直于 z，落在水平面内（是个纯倾斜/翻转轴）。绕一个水平轴做最小翻转时，除非 ng1 恰好落在 xz 平面里（即纯 pitch 倾斜），否则这个旋转的 ZYX 分解里**一般都会带一个非零 yaw 分量**。 

##### 2.为什么yaw正好对应旋转前后x轴在水平面投影的夹角  
   
在 VINS-Fusion 的 `R2ypr()` 里，yaw 的定义就是旋转矩阵把 body 系 x 轴转到世界系后，这个新 x 轴在水平面（xy 平面）上的投影方向角。所以 `FromTwoVectors(ng1, ng2)` 这个最小旋转一旦让 x 轴的水平投影偏转了多少角度，提取出来的 yaw 就正好是多少。两者本质是同一个量。

下面分三步说明为什么它们恰好相等。

第一步：看 `R2ypr` 里 yaw 到底是怎么算的

VINS 的 `R2ypr` 取旋转矩阵第一列 `n = R.col(0)`，然后：

```cpp
double y = atan2(n(1), n(0));   // yaw
```

而 `R.col(0)` 在数学上就是

$$
n = R_0 \cdot e_x = R_0 \cdot \begin{bmatrix}1\\0\\0\end{bmatrix}
$$

也就是把 body 系的 x 轴用 $R_0$ 转一下、表达在世界系里的那个向量。于是

$$
\text{yaw} = \mathrm{atan2}(n_y,\, n_x)
$$

这正是转过去之后的 x 轴在世界系 xy 水平面上的**方位角（水平投影方向角）**。$n_z$ 完全不参与，所以这个角只描述水平投影的朝向。

第二步：用 ZYX 分解证明 yaw 就是 x 轴水平投影角

把任意旋转写成 ZYX 欧拉角形式 $R_0 = R_z(\psi)\,R_y(\theta)\,R_x(\phi)$（yaw-pitch-roll），把它作用到 $e_x$ 上：

$$
R_x(\phi)\,e_x = e_x \quad(\text{绕 x 转不动 x 轴})
$$
$$
R_y(\theta)\,e_x = \begin{bmatrix}\cos\theta\\0\\-\sin\theta\end{bmatrix}
$$
$$
R_z(\psi)\begin{bmatrix}\cos\theta\\0\\-\sin\theta\end{bmatrix}
=\begin{bmatrix}\cos\psi\cos\theta\\ \sin\psi\cos\theta\\ -\sin\theta\end{bmatrix}
$$

取它的水平投影方位角：

$$
\mathrm{atan2}(\sin\psi\cos\theta,\ \cos\psi\cos\theta)=\mathrm{atan2}(\sin\psi,\cos\psi)=\psi
$$

（只要 $\cos\theta>0$，即没倒过来）

**结论很关键**：转过去的 x 轴，其水平投影方位角恰好等于 yaw $\psi$，**与 pitch、roll 完全无关**。pitch/roll 只改变 x 轴的俯仰高低，不改变它在水平面上的指向。

原始 body x 轴 $e_x=(1,0,0)$ 的方位角是 0，所以 x 轴水平投影转过的角度就是

$$
\psi - 0 = \psi = \text{yaw}
$$

这就是为什么 x 轴水平投影转动的角度 = R0 的欧拉角 yaw。

第三步：为什么 `FromTwoVectors` 会产生这个 yaw

`FromTwoVectors(ng1, ng2)` 给出的是把 ng1 转到 ng2 的**最小角度旋转**，旋转轴为

$$
a = ng1 \times ng2,\qquad ng2=(0,0,1)
$$

这个轴垂直于 z，落在水平面内（是个纯倾斜/翻转轴）。绕一个水平轴做最小翻转时，除非 ng1 恰好落在 xz 平面里（即纯 pitch 倾斜），否则这个旋转的 ZYX 分解里**一般都会带一个非零 yaw 分量**。换句话说，只把 z 轴用最短路径扳正这件事，会顺带把 x 轴的水平指向也带偏了——带偏的量正是上面算出的 $\psi$。

这也正是vinsfusion 的初始世界系的x轴朝向 的处理 与 ORBSLAM3 的不同的地方：

- ORBSLAM3 直接用这个最小旋转，不处理 yaw，所以 x 轴水平朝向会随 D435i 朝下时是偏俯仰还是偏横滚而不同，带有随机性。
- vinsfusion 多做了一步：

```cpp
double yaw = Utility::R2ypr(R0).x();
R0 = Utility::ypr2R(Eigen::Vector3d{-yaw, 0, 0}) * R0;
```

把刚才算出的 $\psi$ 用 $R_z(-\psi)$ 左乘抵消掉。抵消后新 $R_0$ 把 body x 轴映射回方位角 0，即**世界系 x 轴和原始 IMU x 轴的水平投影方向保持一致**，只保留 roll/pitch 的重力对齐。所以无论倾斜方式如何，对齐后的 x 轴朝向都稳定一致。

一句话总结

`R2ypr` 里 yaw 的定义（$\mathrm{atan2}(R_{10},R_{00})$，即 $R_0 e_x$ 的水平方位角）天然就是 x 轴水平投影方向这个几何量；而 ZYX 分解又保证这个方位角只由 yaw 决定、不受 pitch/roll 干扰。因此 `FromTwoVectors` 扳正 z 轴时附带给 x 轴水平投影引入的偏转角，必然等于它的 yaw，vinsfusion 才能靠减掉这个 yaw 来锁定 x 轴朝向。



##### 3.为什么顺序是yaw → pitch → roll

这个顺序符合先定朝向，再定姿态的操作逻辑：

    先 yaw：确定要往哪个方向飞（转身）
    再 pitch：确定是平飞、爬升还是俯冲（点头）
    最后 roll：确定机身倾斜角度（侧翻）

反过来的roll-pitch-yaw会导致先侧翻再定方向，不符合直觉。  


yaw/pitch/roll 本质上不解耦：转动时顺序敏感，提取时 pitch/roll 依赖 yaw，极端姿态下还会发生万向锁导致自由度退化。只有在接近水平的小角度下才能近似当作独立。这也是vinsfusion内部坚持用四元数、只在初始化和输出时才碰欧拉角的根本原因。  

所以不能独立地看yaw pitch roll。  

下面截图于《视觉SLAM十四讲》P54  
![输入图片说明](picture/202607052242.png)

##### 4.为什么计算这两个向量的旋转就是IMU坐标系和重力对齐世界系之间的旋转    

IMU加速度计测量到的重力在IMU系下坐标为 [0, -9.8, 0]^T，归一化后为 ng1 = [0, -1, 0]^T。我们希望在重力对齐世界系中重力方向与Z轴 ng2 = [0, 0, 1]^T 对齐。那我们旋转IMU坐标系，使得IMU坐标系的Z轴（[0, 0, 1]^T）和ng1 = [0, -1, 0]^T重合，那么此时的IMU坐标系就可以视为重力对齐的世界系了对吧，所以Z轴（[0, 0, 1]^T）到ng1 = [0, -1, 0]^T的旋转也就是IMU坐标系到世界系的旋转，所以我们直接计算[0, 0, 1]^T和[0, -1, 0]^T的旋转就可以了，所以就使用了R0 = Eigen::Quaterniond::FromTwoVectors(ng1, ng2).toRotationMatrix();    


##### 5.如果第0帧IMU的x轴完全垂直，和重力平行，会怎么样  

第0帧IMU的x轴完全垂直，和重力平行，这时会遇到万向节死锁（Gimbal Lock） 问题。  

在g2R函数里是通过R2ypr函数得到的偏航  
```
R0 = Eigen::Quaterniond::FromTwoVectors(ng1, ng2).toRotationMatrix();

double yaw = Utility::R2ypr(R0).x()
```

在R2ypr()函数中，具体实现如下  
```
static Eigen::Vector3d R2ypr(const Eigen::Matrix3d &R)
{
    Eigen::Vector3d n = R.col(0);  // R矩阵的第一列，即x轴
    // ...
    double y = atan2(n(1), n(0));  // yaw角的计算
    // ...
}
```

    yaw 的计算公式是：y = atan2(n(1), n(0))

    其中 n = R.col(0) 是 x 轴在世界坐标系中的方向

    如果 x 轴垂直朝上，那么：
        n = [0, 0, ±1]
        n(0) = 0, n(1) = 0
        yaw = atan2(0, 0)

    atan2(0, 0) 在数学上是未定义的，不同实现可能返回 0 或其他值

当 x 轴垂直时，pitch 角度为 ±90°，这正是欧拉角表示的万向节死锁状态。  

但对于正常移动机器人、无人机、手持设备等场景，IMU 的 x 轴通常不会正好竖直。以D435i为例，除非你把D435i竖着垂直固定（如下图所示），但是一般没有人这么用D435i，一般是横着固定然后改变其俯仰，所以不管是imu系还是相机系的x轴都是基本和水平面平行的，其水平面投影是很清晰且固定唯一的。  
![输入图片说明](picture/202605191744.png)  

#### D435i例子分析  
对于D435i正朝前的情况做个分析   
```
averAcc = [0, -9.8, 0]^T   
```
一个满足条件的旋转矩阵是绕 x 轴旋转 -90°：```R0 = RotX(-90°)```  
矩阵为：
```
R0 =
[ 1   0   0
  0   0   1
  0  -1   0 ]
```

```
R0 =
[ 1   0   0
  0   0   1
  0  -1   0 ]
```
在 VINS-Fusion 的 Utility::R2ypr() 定义下：
```
yaw   = 0°
pitch = 0°
roll  = 90°
```
对应关系是：
```
    yaw 绕 z 轴
    pitch 绕 y 轴
    roll 绕 x 轴
```
所以它就是绕 x 轴旋转 +90°   

还可以得出一个结论，重力对齐时，如果只需要单纯绕x轴转或者绕y轴转不需要绕z轴转就可以使得z轴垂直向上，此时yaw就为0，但是确实存在一些情况，最短路径情况下，没法单纯x轴转或者绕y轴，使得z轴垂直朝上，或者这么说不绕z轴单纯绕x或者y也可以使得z轴朝上，只是这样不是最短路径，不是最小角度，比如让 D435i 绕自己的 z_imu 轴转一个角度，也就是让相机左右侧倾，比如左边抬高、右边压低，或者反过来。


验证一下：
```
R0 * [0, -1, 0]^T = [0, 0, 1]^T
```
所以：```Matrix3d R0 = Utility::g2R(averAcc);```  
理想输出大概是：
```
R0 ≈
[ 1   0   0
  0   0   1
  0  -1   0 ]
```
这个 R0 就是：```R_wb0```  
即初始 IMU/body 坐标系到世界坐标系的旋转。


对于：
```
R0 =
[ 1   0   0
  0   0   1
  0  -1   0 ]
```
它对应的欧拉角大致是：
```
yaw   ≈ 0°
pitch ≈ 0°
roll  ≈ -90°
```
所以：```double yaw = Utility::R2ypr(R0).x();```  
得到：```yaw ≈ 0°```  
这里的 yaw 是绕世界系竖直轴的水平旋转。由于单靠加速度只能确定竖直方向，不能确定水平朝向，所以 yaw 是不可观的。  



```R0 = Utility::ypr2R(Eigen::Vector3d{-yaw, 0, 0}) * R0;``` 这一步是为了去掉 yaw。 
含义是：把初始姿态中的 yaw 归零

因为：

加速度只能确定 roll / pitch
不能确定 yaw

对于理想 D435i 平放情况：```yaw ≈ 0°```  
所以：```Utility::ypr2R([-yaw, 0, 0]) ≈ I```  
最终：R0 基本不变

仍然是：
```
R0 ≈
[ 1   0   0
  0   0   1
  0  -1   0 ]
```


**Rs[0] = R0;** 

最后：```Rs[0] = R0;```  
也就是：```Rs[0] = R_wb0```  
表示：第 0 帧 IMU 坐标系到世界坐标系的旋转

满足：```p_w = Rs[0] * p_b + Ps[0]```  
理想情况下：
```
Rs[0] =
[ 1   0   0
  0   0   1
  0  -1   0 ]
```
看这个矩阵的列向量：

第 1 列：[1,  0,  0]^T  表示 +x_imu 在世界系下的方向  
第 2 列：[0,  0, -1]^T  表示 +y_imu 在世界系下的方向  
第 3 列：[0,  1,  0]^T  表示 +z_imu 在世界系下的方向  

所以：
```
+x_imu → +x_w
+y_imu → -z_w
+z_imu → +y_w
```
反过来看世界系方向：
```
+x_w ≈ +x_imu
+y_w ≈ +z_imu
+z_w ≈ -y_imu  
```



 `g2R()` 内部变量为：

| 代码变量 | 理想取值 | 含义 |
|---|---|---|
| `g` | `[0, -9.8, 0]^T` | 传入的平均加速度 `averAcc` |
| `ng1` | `[0, -1, 0]^T` | 归一化后的加速度方向，即向上方向 |
| `ng2` | `[0, 0, 1]^T` | 世界系期望的 `+z_w` 方向 |
| `Quaterniond::FromTwoVectors(ng1, ng2)` | `q ≈ [w=0.7071, x=-0.7071, y=0, z=0]` | 从 `ng1` 旋到 `ng2` 的最短旋转 |
| `R0`，第一次 | `RotX(-90°)` | 把 `-y_imu` 转到 `+z_w` |
| `R0` 矩阵 | `[ [1,0,0], [0,0,1], [0,-1,0] ]` | IMU 到世界的初始旋转 |
| `Utility::R2ypr(R0)` | `[0, 0, -90]^T` | yaw/pitch/roll，单位 degree |
| `yaw` | `0°` | 水平偏航角 |
| `Utility::ypr2R([-yaw,0,0])` | `I` | yaw消为0 |
| `R0`，最终 | `[ [1,0,0], [0,0,1], [0,-1,0] ]` | `g2R()` 返回值 |  


g2R()里面这两句真正起作用是什么时候呢，就是imu坐标系的x轴的水平投影和重力对齐后的坐标系的x轴不重合的情况下，正常D435i正着平放或者俯仰有转动的情况下，重力对齐时其实x轴没有动（因为重力对齐时就是绕x轴转动就可以了），所以yaw = Utility::R2ypr(R0).x();得到的yaw是0。
```
    double yaw = Utility::R2ypr(R0).x();

    R0 = Utility::ypr2R(Eigen::Vector3d{-yaw, 0, 0}) * R0;
```


Utility::g2R函数里面已经对R0进行一次yaw归0了，Estimator::initFirstIMUPose函数又对R0进行一次yaw归0，这个我认为有些多余，实际Estimator::initFirstIMUPose函数这层对R0进行的yaw归0应该没有起作用，因为R0的yaw已经是0了，可能作者为了更保险点吧，其实initFirstIMUPose函数里下面这两句可以删掉。  

```
    double yaw = Utility::R2ypr(R0).x();
    R0 = Utility::ypr2R(Eigen::Vector3d{-yaw, 0, 0}) * R0;
```

#### 最短路径旋转后偏航不为0的例子

举个yaw不为0的例子，方便理解
这个时候最终的R0就不是最短路径旋转了。    
把 D435i 从水平平放开始，绕 z_imu 轴侧倾 30°。

理想情况下：
```
averAcc ≈ [4.9, -8.49, 0]^T
```
归一化：
```
ng1 ≈ [0.5, -0.866, 0]^T
```
g2R() 中：
```
Eigen::Vector3d ng1 = g.normalized();
Eigen::Vector3d ng2{0, 0, 1.0};
```
取值：
```
ng1 ≈ [0.5, -0.866, 0]^T
ng2 =  [0,    0,     1]^T
```
FromTwoVectors() 得到一个旋转矩阵 R0，

$R_{\text{align}} \approx \begin{bmatrix} 0.75 & 0.433 & -0.5 \\ 0.433 & 0.25 & 0.866 \\ 0.5 & -0.866 & 0 \end{bmatrix}$

满足：```R0 * ng1 = [0, 0, 1]^T```  
然后：```double yaw = Utility::R2ypr(R0).x();```  
大约得到：```yaw ≈ 30°```  
接着：```R0 = Utility::ypr2R(Eigen::Vector3d{-yaw, 0, 0}) * R0;```  
会把这个 30° yaw 消掉。

所以 g2R() 返回的 R0 最终 yaw 仍然接近 0。  
此时的R0为  

$R_{\text{final}} \approx \begin{bmatrix} 0.866 & 0.5 & 0 \\ 0 & 0 & 1 \\ 0.5 & -0.866 & 0 \end{bmatrix}$


而且注意，这个去掉 30° yaw”后的重力对齐世界系，其 x 轴就是 D435i 当前姿态下 IMU x 轴的水平投影方向，这个不是巧合。

在 g2R()函数 中：
```
R0 = FromTwoVectors(ng1, ng2);
yaw = R2ypr(R0).x();
R0 = Rz(-yaw) * R0;
```
这套操作的几何效果就是：

1. 先把 averAcc / ng1 对齐到世界 z 轴；
2. 再绕世界 z 轴旋转，把 yaw 归零；
3. yaw 归零后，世界 x 轴就等价于当前 IMU x 轴在水平面上的投影方向。

所以对于所有正常摆放情况，只要：

IMU x 轴没有和重力方向平行或反平行

最终得到的 yaw 归零的重力对齐世界系都满足：
```
x_w = 当前 D435i/IMU 的 x_imu 轴的水平投影方向
z_w = averAcc / ng1 方向
y_w = 右手系确定
```
### 总结
总结一下就是，首先按照最短路径，把Z轴转到竖直，这个时候x轴肯定在水平面，但是原始imu的x轴（没有重力对齐时的）在水平面肯定也有一个水平投影，这个水平投影和转到水平面的x轴一般不会重合有一定角度，再把世界系绕Z轴也就是水平转动，使得两个轴重合，也就是说世界系的x轴是由原始imu的x轴的水平投影决定的。ORBSLAM3是只有重力对齐这个过程，没有水平转这个过程，所以它重力对齐后的x轴就是重力对齐时转到哪里就是哪里，不会再进一步水平转一下。    

双目IMU静止初始化的情况下，vinsfusion这个初始位姿的核心原则就是，首先世界系肯定是重力对齐了的，第二个，初始的偏航必须为0，所以它要调整初始的imu的x轴的水平投影和初始的世界系的x轴是同一个方向是重合的，初始的imu的x轴的水平投影这个是客观确定好了的，人为改不了，所以改的是初始世界系的x轴方向。 所以我之前的测试感受是对的，跑vins-fusion时，D435i垂直朝下我专门测试了下，俯仰倾斜得多一些或者横滚倾斜的多一些，重力对齐后的x轴朝向都是一致的，都是和原先的x轴方向一致。ORBSLAM3的初始偏航它就不一定是0，vinsfusion的初始imu位姿偏航一定是0（/vins_estimator/odometry话题对应位姿），俯仰和横滚不一定。  




## 单目IMU情形  

对于单目imu情形的初始化，初始化后世界系的 x​ 轴也满足和对应imu坐标系的x轴的水平投影重合，
但需要注意的是参照的是初始化成功时当前滑窗中的第0帧对应的IMU坐标系x轴的水平投影，不是初始化成功的当前最新帧，也不一定是程序运行以来的第一帧。也就是初始化成功时滑窗内第0帧对应的imu坐标系在重力对齐世界系下的位姿的偏航是0。  

这里解释一点，如何知道滑窗第0帧图像对应的imu坐标系？单目IMU初始化开始时的求解(包括重力向量g)都是在滑窗第0帧相机系下求解的，第0帧图像对应的imu坐标系可以靠标定好的相机IMU外参获得，不用去读取同时刻的IMU数据来获取。

更具体地讲是刚满足var>=0.25时的那个滑窗里的第0帧（当然还需要保证环境特征点充足，后续视觉SFM可以成功完成，这个一般没有问题，从严谨的角度说一下，代码里有这个判断）。在相机静止或者运动不大时，滑窗内的相机帧是不断在流动进出的，也就是滑窗在滑动，当某个时刻，滑窗里的相机帧对应的imu数据的var>=0.25时，就取此时滑窗里的相机帧和对应的imu数据做初始化。    
$$
\text{var} =
\sqrt{\frac{1}{N}\sum_{i=1}^{N}\|g_i-\bar{g}\|^2}
$$  

之所以是滑窗第0帧，因为```double yaw = Utility::R2ypr(R0 * Rs[0]).x();```这里是用的Rs[0]，Rs[0]在乘rot_diff之前是滑动窗口中第0个图像帧时刻的IMU坐标系在滑动窗口中第0个图像帧相机系下的旋转，乘rot_diff之后是滑动窗口中第0个图像帧时刻的IMU坐标系(也即是body系)在世界坐标系下的旋转。double yaw = Utility::R2ypr(R0 * Rs[0]).x();R0 = Utility::ypr2R(Eigen::Vector3d{-yaw, 0, 0}) * R0;这段代码的操作就是为了保证rot_diff乘Rs[0]之后的偏航为0，也就是滑动窗口中第0个图像帧时刻的IMU坐标系(也即是body系)在世界坐标系下的旋转所对应的偏航为0。所以滑窗里第0个图像帧时刻的IMU坐标系的x轴在水平面的投影决定着重力对齐世界系的x轴朝向。          
bool Estimator::visualInitialAlign()函数里  
```
    Matrix3d R0 = Utility::g2R(g);
    double yaw = Utility::R2ypr(R0 * Rs[0]).x();
    R0 = Utility::ypr2R(Eigen::Vector3d{-yaw, 0, 0}) * R0;
    g = R0 * g;
    //Matrix3d rot_diff = R0 * Rs[0].transpose();
    Matrix3d rot_diff = R0;
    for (int i = 0; i <= frame_count; i++)
    {
        Ps[i] = rot_diff * Ps[i];
        Rs[i] = rot_diff * Rs[i];
        Vs[i] = rot_diff * Vs[i];
    }
```

vinsfusion单目IMU初始化时，在求解了陀螺仪零偏和在VisualIMUAlignment函数中通过线性超定方程解算出重力向量、尺度和速度后，此时的Rs[0]是在滑窗里的第0图像帧所对应的imu坐标系在滑窗里的第0图像帧的相机坐标系下的旋转，那很明显Rs[0]的值就来自于标定的双目IMU的外参，Rs[1]是在滑窗里的第1图像帧所对应的imu坐标系在滑窗里的第0图像帧的相机坐标系下的旋转，其他的以此类推，此时的g是也是在滑窗里的第0图像帧的相机坐标系下重力向量的值，g2R(g)函数得到的R0就是滑窗里的第0图像帧的相机坐标系在重力对齐世界系下的旋转(偏航消为0，也就是此时R0对应的重力对齐世界系的x轴由第0图像帧的相机坐标系的x轴的水平面投影决定)，R0* Rs[0]得到的结果就是滑窗里的第0图像帧所对应的imu坐标系在重力对齐世界系下的旋转，然后再把R0* Rs[0]的偏航消为0，此时重力对齐世界系的x轴由第0图像帧所对应的imu坐标系的x轴的水平面投影决定。（因为重力对齐世界系不管怎么转偏航都还是重力对齐世界系，所以里面经历了两次消偏航的操作没啥问题，保证最后一次消偏航为0是对着第0图像帧所对应的imu坐标系的x轴的水平面投影就行）

g = R0 * g;就是把原本滑窗里的第0图像帧的相机坐标系下重力向量的值转为重力对齐世界系下重力向量的值，因为R0就是滑窗里的第0图像帧的相机坐标系在重力对齐世界系下的旋转。  

在 Rs[i] = rot_diff * Rs[i]; 这里，对于Rs[0]，其更新后的Rs[0]的偏航肯定是0，为什么呢，因为```double yaw = Utility::R2ypr(R0 * Rs[0]).x();R0 = Utility::ypr2R(Eigen::Vector3d{-yaw, 0, 0}) * R0;```这里已经提前演算一遍了，通过旋转R0也就是rot_diff的偏航保证rot_diff * Rs[0]后更新的Rs[0]的偏航一定是0。  


但是这个初始化成功时的滑窗内的第0帧对应的imu坐标系在重力对齐世界系下的位姿(即偏航正好为0时的位姿)并不会通过/vins_estimator/odometry话题发出来，因为/vins_estimator/odometry话题永远发布的滑窗内最后一帧对应的imu坐标系在重力对齐世界系下的位姿，而且是初始化完成之后才开始发布，具体可见VINS-Fusion/vins_estimator/src/utility/visualization.cpp里的pubOdometry函数，里面位姿赋值代码如：odometry.pose.pose.position.x = estimator.Ps[WINDOW_SIZE].x();是取的滑窗内最后一帧对应的imu坐标系在世界系下的位姿进行的赋值。    

下图是vinsfusion单目IMU初始化代码流程图    
![输入图片说明](picture/202609061057.PNG)

先说一些单目IMU初始化的基础知识：    

单目IMU初始化，需要确定的量有(在视觉SFM完成的基础上)，陀螺仪偏置，加速度计偏置，初始速度，重力向量，尺度。  

很多人对于估计陀螺仪偏置，加速度计偏置没有很直观的感觉，是看到别人这么说所以知道要这么做，因为很多人不清楚陀螺仪偏置，加速度计偏置到底是多大，产生的影响是多大，所以不清楚它的必要性，后面我会专门说一下。

对于单目IMU初始化，我们整体上可以这么理解：
SFM的结果是可靠的，所以初始化不改变SFM结果里相机帧的相对的R和t(不含尺度时)，这点要抓清楚。 只做整体的拉伸和旋转。 相反SFM帮助IMU校正陀螺仪偏置，求出初始速度，求出重力，最后IMU才帮助视觉恢复下尺度。  
SFM不帮IMU得到陀螺仪偏置，初始速度，重力，它也没办法得到很好的尺度。  

为什么还需要估计速度，估计速度是对IMU而言的，纯图像相机帧和地图点不需要速度呀，但是IMU不行，比如物体是匀速直线运行，和物体静止时，IMU数据是一样的。所以需要估计初始速度，不然积分得到的位置不准，IMU估计的位置不准，那视觉IMU联合恢复的尺度自然也不准。  



vinsfusion单目IMU初始化采用视觉和 IMU 的松耦合方案，首先用 SFM 求解滑窗内所有帧的位姿，和所有路标点的 3D 位置，然后跟 IMU 预积分的值对齐，求解重力方向、尺度因子、陀螺仪 bias 及每一帧对应的速度。  

vinsfusion的单目IMU初始化有专门的论文，也是vins-mono的单目IMU初始化论文：秦通2017 Robust initialization of monocular visual-inertial estimation on aerial robots （vins-mono初始化的论文），https://github.com/HKUST-Aerial-Robotics/VINS-Mobile/blob/master/README.md里有把这篇论文列出来。  


vinsfusion单目IMU初始化的视觉SFM结果和IMU预积分结果对齐部分主要可以分为下面四个操作  
(1) 先求陀螺仪零偏  
(2) 求解重力向量、尺度及每一帧对应的速度  
(3) 重力向量的进一步优化(2自由度)  
(4) 基于重力向量得到重力对齐世界系 

需要说明一下，单目IMU的初始化并不止vinsfusion这一种求解方式，vinsfusion的单目IMU初始化某种程度上为了追求速度牺牲了一些精度，vinsfusion的单目IMU初始化初始化仅需1～2s(ORBSLAM3初始化论文里说vins-mono完成初始化仅需1～2s，vins-mono初始化论文里有写，四旋翼在空中飞行状态下启动视觉惯性系统，初始化在1秒内完成，自己实际运行时也差不多，分析vinsfusion的单目IMU初始化代码也可以得出初始化时间在1秒左右的结论)，vins的单目IMU初始化论文里写了它追求的是动态实时初始化，而ORBSLAM3的单目IMU初始化时间如果按照完成VIBA2来算则需要15秒，ORBSLAM3的初始化则更追求精度。  

具体初始化时间，我们从代码也可以推断出来，顺利的话，滑窗填满就可以开始初始化了，滑窗填满需要WINDOW_SIZE+1帧(因为第一帧的frame_count是0，这个我亲自分析了代码可以确认，frame_count初始值是0，这个在Estimator::clearState()函数里赋值，Estimator::processImage函数里面第一帧在初始化中处理了之后才frame_count++，所以第二帧的frame_count才为1，这样滑窗中有 WINDOW_SIZE + 1 个图帧，相邻帧之间正好有 WINDOW_SIZE 段 IMU 预积分/帧间约束)，WINDOW_SIZE在parameters.h里赋值为const int WINDOW_SIZE = 10;
VINS-Fusion/blob/master/vins_estimator/src/estimator/estimator.cpp  
```
    if (solver_flag == INITIAL)
    {
        // monocular + IMU initilization
        if (!STEREO && USE_IMU)
        {
            if (frame_count == WINDOW_SIZE)
            {
                bool result = false;
                if(ESTIMATE_EXTRINSIC != 2 && (header - initial_timestamp) > 0.1)
                {
                    result = initialStructure();
                    initial_timestamp = header;   
                }
                if(result)
                {
                    optimization();
                    updateLatestStates();
                    solver_flag = NON_LINEAR;
                    slideWindow();
                    ROS_INFO("Initialization finish!");
                }
                else
                    slideWindow();
            }
        }

```


bool Estimator::initialStructure()函数里有个判断，这个要求了IMU需要有一定的激励才会真正开始初始化  



```
        double var = 0;
        for (frame_it = all_image_frame.begin(), frame_it++; frame_it != all_image_frame.end(); frame_it++)
        {
            double dt = frame_it->second.pre_integration->sum_dt;
            Vector3d tmp_g = frame_it->second.pre_integration->delta_v / dt;
            var += (tmp_g - aver_g).transpose() * (tmp_g - aver_g);
            //cout << "frame g " << tmp_g.transpose() << endl;
        }
        var = sqrt(var / ((int)all_image_frame.size() - 1));
        //ROS_WARN("IMU variation %f!", var);
        if(var < 0.25)
        {
            ROS_INFO("IMU excitation not enouth!");
            //return false;
        }

```


```var = sqrt(var / ((int)all_image_frame.size() - 1))```对应数学公式：

$$
\text{var} =
\sqrt{\frac{1}{N}\sum_{i=1}^{N}\|g_i-\bar{g}\|^2}
$$  

var反映了不同帧之间 IMU 平均加速度变化的整体幅度：

    var 较小：各帧的 tmp_g 很接近，IMU 激励不足，例如长时间静止或匀速直线运动；
    var 较大：各帧的 tmp_g 变化明显，说明设备有旋转、加减速等运动，IMU 更容易观测和估计重力、速度以及尺度。



这里以10hz图像送入后端进行优化，发布10hz的/vins_estimator/odometry位姿话题为例（具体订阅的图像话题频率和送入后端以及发布位姿话题频率的关系可以见我的这篇文章 https://blog.csdn.net/sinat_16643223/article/details/164135982 ），当D435i开始移动后，一秒左右滑窗就会填满并开始初始化相关的计算，这个计算一般也是毫秒级别的，所有整个初始化时间确实就是一秒左右。

而且这个填满的滑窗的第0帧对应的imu坐标系的x轴会影响最后重力对齐世界系的x轴朝向。    




因为vinsfusion单目IMU初始化的这种特性，所以其在初始化时，陀螺仪偏置仅靠雅可比简单线性更新一次，不追求很准，加速度计偏置干脆不估计了，才1-2秒的初始化时间，陀螺仪偏置和加速度计偏置其实影响也没有那么大。而ORBSLAM3的单目IMU初始化的VIBA2阶段优化的数据时间跨度达到十几秒，这个时候偏置的作用就会比较明显，优化出一个更为精确的偏置就相对容易也很有必要。     
以D435i的imu（型号BMI055）为例，陀螺仪零偏才1度每秒左右(基于BMI055数据手册)。   
我们也可以基于实际数据看一下，下面是D435i静止放置时的输出，当然严格意义上看零偏应该是用静止时陀螺仪输出的均值，这样可以消去一些随机噪声，但是下面截图里的单次输出也可以大略看出零偏的大体量级。    
角速度的单位在 https://docs.ros.org/en/noetic/api/sensor_msgs/html/msg/Imu.html 里面有说，是弧度每秒。   
```
# Accelerations should be in m/s^2 (not in g's), and rotational velocity should be in rad/sec  
```
把下面角速度乘以57.2958由弧度换算成度也才0.几度每秒    
![输入图片说明](picture/202604281036.png)

而BMI055的数据手册里写的陀螺仪偏置是大约1度每秒。  
BMI055的陀螺仪偏置  
![输入图片说明](picture/202608271143.png)  
BMI055的加速度计偏置    
![输入图片说明](picture/202608271145.png)  

有的飞控IMU喜欢用BMI088，跑vinsfusion时有时也会用飞控IMU，我们把BMI088的偏置参数也列出来，陀螺仪零偏和BMI055一样，加速度计零偏比BMI055好些。  
BMI088的陀螺仪偏置   
![输入图片说明](picture/202608271149.png)  
BMI088的加速度计偏置   
![输入图片说明](picture/202608271150.png)

前面说到单目IMU的初始化并不止vinsfusion这一种求解方式，比如VI_ORB_SLAM的单目IMU初始化步骤是：  
①基于纯视觉信息对陀螺仪Bias进行估计；  
②在不考虑加速度计Bias的情况下，基于预积分算法和纯视觉信息构建融合尺度信息、重力向量的运动约束方程组，求解方程组对尺度信息和重力向量进行初步估计；  
③在第二步运动约束方程组中加入加速度计Bias和重力细化项重新求解，获得加速度计Bias估计值以及细化后的尺度信息和重力向量；  
④将前三步求得的初始化参数代入系统运动方程中，求解获得不同时刻的系统速度向量。  

而ORBSLAM3的单目IMU初始化方法又有所不同，陀螺仪偏置，加速度计偏置，初始速度，重力，尺度是直接放在一起进行非线性优化了，这种我反而觉得简洁优美好理解一些。    
更多可以看看 视觉惯性导航系统初始化方法综述 这篇论文(https://www.sciopen.com/local/article_pdf/10.11887/j.cn.202302002.pdf )。  

vinsfusion单目IMU初始化相关函数定义都在vins_estimator/src/initial/文件夹下。
里面有这些代码文件  
```
initial_aligment.cpp
initial_alignment.h
initial_ex_rotation.cpp
initial_ex_rotation.h
initial_sfm.cpp
initial_sfm.h
solve_5pts.cpp
solve_5pts.h 
```

这些代码文件作用如下  
1. `solve_5pts.h / solve_5pts.cpp` —— 两视图对极几何求解
作为初始化的**最底层基础工具**。

- 核心类：`MotionEstimator`
- 核心函数：`solveRelativeRT(corres, R, T)`
- 实现内容：
  - 重写了 OpenCV 的 `decomposeEssentialMat`、`recoverPose`，用于从本质矩阵 E 中分解出 R、t；
  - 用 5 点法 + RANSAC（`cv::findFundamentalMat`/E）从两帧之间的归一化特征点对应 `corres` 求解 **相对旋转 R 和平移方向 t**；
  - 通过 cheirality check（前方交会、深度为正的内点比例）过滤错误解。


2. `initial_sfm.h / initial_sfm.cpp` —— 纯视觉全局 SfM
建立在 5 点法之上的**滑动窗口内全局 Structure from Motion**。

- 核心类：`GlobalSFM`，辅助结构 `SFMFeature`、Ceres 代价函数 `ReprojectionError3D`
- 核心函数：`construct(...)`
- 流程：
  1. 选定一个参考帧 `l`，用 5 点法（`solveRelativeRT`）得到参考帧到最新帧的相对位姿；
  2. 以这两个帧的位姿为基准，对中间帧依次用 PnP 求解位姿，并三角化新的特征；
  3. 反向对 `l` 之前的帧也做同样的 PnP + 三角化；
  4. 最后用 **Ceres Full Bundle Adjustment** 对所有帧位姿和特征 3D 点做整体优化（固定参考帧位姿和最新帧位置以消除规范自由度）。

输出：滑窗内**所有关键帧在视觉坐标系下的位姿** + **特征 3D 坐标**（仍然是任意尺度）。


3. `initial_ex_rotation.h / initial_ex_rotation.cpp` —— 相机-IMU 旋转外参在线标定
独立负责 **q_bc（IMU 与相机之间的旋转外参）** 的初值估计。

- 核心类：`InitialEXRotation`
- 核心函数：`CalibrationExRotation(corres, delta_q_imu, calib_ric_result)`
- 原理：
  - 视觉端通过 `solveRelativeR(corres)` 得到两帧间的相机相对旋转 $R_{ck}^{ck+1}$；
  - IMU 端预积分得到 $q_{bk}^{bk+1}$；
  - 两者满足约束 $R_{bc} \cdot R_{ck}^{ck+1} = R_{bk}^{bk+1} \cdot R_{bc}$；
  - 把它写成 $[Q_l - Q_r] \cdot q_{bc} = 0$，多帧约束累积成一个齐次线性方程组，对 A 做 SVD，**最小奇异值对应的奇异向量即为 q_bc**；
  - 当倒数第二个奇异值足够大（说明运动激励充分）时，认为标定收敛。

> 这一步在 `ESTIMATE_EXTRINSIC == 2`（外参完全未知）时使用。


4. `initial_alignment.h / initial_alignment.cpp` —— 视觉-惯性对齐
初始化的**收尾环节**，把上面 SfM 得到的视觉结构与 IMU 预积分对齐。

- 关键结构：`ImageFrame`（每一帧的特征、预积分、位姿打包）
- 核心函数：`VisualIMUAlignment(...)`，内部分三步：
  1. **`solveGyroscopeBias`**：用相邻帧的视觉相对旋转与 IMU 预积分旋转之差，最小二乘求解陀螺零偏 bg，并用新 bg 重传播；
  2. **`LinearAlignment`**：构建线性方程组同时求解每帧速度 v、重力 g、尺度 s；
  3. **`RefineGravity`**：把 g 约束在重力模长（9.805）的球面切平面上做参数化，再次迭代精化 g 与 尺度s 和 每帧速度 v。

输出：陀螺零偏 bg、各帧速度 v、重力向量 g、单目尺度 s —— 至此初始化完成，可进入后端紧耦合优化。    


#### 为什么vinsfusion把陀螺仪零偏bg单独先求解，而不是和各帧速度v、重力向量g、尺度s一起求解 

单独先求解陀螺仪零偏似乎是单目IMU非联合初始化的共通选择了，vinsfusion和VI-ORB-SLAM的单目IMU初始化都是这么做的。    

但这么做不是必须的，这么做有这么做的好处也有这么做的缺点，ORBSLAM3的单目IMU初始化就是陀螺仪偏置，加速度计偏置，初始速度，重力，尺度是直接放在一起进行非线性优化了，没有分步骤。分步骤求解可能计算上相对简单些，但是不同的惯性参数在不同步骤中分别求解，而非一次求解，忽略了参数间的相关性。   

真正看IMU预积分公式，就很明显地发现，最复杂的部分就是在处理旋转上，也是主要非线性的地方，单纯加速度，速度和位置的关系公式其实是很简单的，就是中学物理的基本力学知识。  

在 IMU 的预积分理论中，位移（$\Delta p$）、速度（$\Delta v$）和旋转（$\Delta q$）的变化是相互耦合的：
* **旋转 $\Delta q$**：只受到陀螺仪测量值和陀螺仪零偏 $b_g$ 的影响。
* **速度 $\Delta v$ 和位移 $\Delta p$**：受到加速度计和重力 $g$ 的影响，但是它们在相对积分推演时，**必须依赖于每一时刻的旋转矩阵 $R$** 将加速度投影到世界坐标系。

如果把 $b_g$, $v$, $g$, $s$ 放在一个大方程里，位移/速度积分项里，需要将重力 $g$ 或者各帧速度 $v$ 乘以由当前 $b_g$ 决定的旋转矩阵 $R(b_g)$。  
未知数 $g$（或者 $v$）与 未知数 $b_g$ 包含在了类似于 $g \times f(b_g)$ 这样的乘积或三角函数关系中，这就变成了一个**高度非线性的非凸优化问题**。如果没有良好的初值，这种非线性系统很难通过一次迭代收敛，且极易陷入局部最优。  


把陀螺零偏 bg 单独先求解，然后再各帧速度 v、重力向量 g、单目尺度 s 一起求解，可以将一个高度非线性的问题转化为一个相对简单的非线性问题和一个线性最小二乘问题，而这个相对简单的非线性问题也就是陀螺仪零偏的求解vins也是进一步一阶线性化求解，也就是基于预积分旋转对陀螺仪零偏的雅可比直接得到零偏的更新量，也就是相当于vins把一个相对复杂的非线性优化变为了两个相对简单的线性问题，简化了计算，当然这样也牺牲了陀螺仪零偏的估计精度，但我们前面也分析过，vinsfusion追求初始化速度，实际初始化时间就1-2秒，陀螺仪零偏造成的影响很有限，通过非线性优化求出一个更为精确的陀螺仪零偏可能意义不是那么大。     


当旋转被固定后，位移和速度的传播模型变成了严格的线性关系：
$p_j = p_i + v_i \Delta t - \frac{1}{2}g \Delta t^2 + R_i \Delta p_{imu}$
此时，视觉提供的轨迹带有未知尺度 $s$ (即 $p = s \cdot \bar{p}_{visual}$)。
在这个方程里，未知数只有 $s$（标量），$v_i$（向量），$g$（向量），且它们之间全是加法和简单的系数乘法（如时间 $\Delta t$ 或已知的 $R_i$）。
因此，代码可以在 `LinearAlignment` 中轻松地构建出一个巨大的线性矩阵方程 `tmp_A`（包含尺度、重力、速度的系数矩阵块）并用 `A.ldlt().solve(b)` 一次性得到代数闭式解。
 

#### 为什么vinsfusion单目IMU初始化时没有估计加速度计偏置  


一般资料里就是简单说加速度计的偏置对初始化影响不大所以就不估计了，比较粗糙  

这个在vins-mono的初始化论文 Robust Initialization of Monocular Visual-Inertial Estimation on Aerial Robots 里其实有详细说明  

首先在 相关工作 一节里说

与文献 Visual-inertial monocular SLAM with map reuse 类似，为保证初始化速度，初始阶段忽略加速度零偏。我们发现加速度零偏通常与重力耦合，可观测性较差。 

Visual-inertial monocular SLAM with map reuse论文里面的表述是：  
So far we have not considered accelerometer bias when computing scale and gravity. Just incorporating accelerometer biases in (12) will heavily increase the chance of having an ill-conditioned system, because gravity and accelerometer biases are hard to distinguish [15].
翻译过来是：到目前为止，在计算尺度和重力时，我们还没有考虑加速度计偏置。若直接将加速度计偏置引入公式（12），系统很容易变得病态，因为重力和加速度计偏置很难区分 [15]。  

 Visual-inertial monocular SLAM with map reuse 也是VI_ORB_SLAM的论文，是一篇由 ORB-SLAM 原作者提出的、将 ORB-SLAM 扩展到单目视觉惯性 SLAM并支持地图复用的论文，可以看作 ORB-SLAM 系列从纯视觉走向视觉惯性的重要早期工作。    
但VI_ORB_SLAM最终还是在初始化里估计了加速度计偏置的，它所说的到目前为止，在计算尺度和重力时，我们还没有考虑加速度计偏置，是初始化的前两步不考虑加速度计偏置，但是在第三步加入了加速度计偏置的求解的，它的完整初始化步骤如下：  
①基于纯视觉信息对陀螺仪Bias进行估计；  
②在不考虑加速度计Bias的情况下，基于预积分算法和纯视觉信息构建融合尺度信息、重力向量的运动约束方程组，求解方程组对尺度信息和重力向量进行初步估计；  
③在第二步运动约束方程组中加入加速度计Bias和重力细化项重新求解，获得加速度计Bias估计值以及细化后的尺度信息和重力向量；  
④将前三步求得的初始化参数代入系统运动方程中，求解获得不同时刻的系统速度向量。  

ORBSLAM3也在初始化里估计了加速度计偏置，这个和vins是不同的。  
void LocalMapping::InitializeIMU(float priorG,float priorA,bool bFIBA)函数里  
![输入图片说明](picture/202608250932.png)


然后在 讨论 一节里有说  

要使单目VINS除全局位置偏移与偏航角外具备完全可观测性，视觉与IMU因子均需要足够的激励。通过选取若干具有充足视差的空间分离帧，可以保证视觉模块的可观测性。但SfM窗口内的IMU测量不一定能让整个系统满足可观测性，对于旋翼微型飞行器，直线轨迹、零加速度运动等退化运动是不可避免的，这是将单目VINS应用于空中机器人的共性问题。

直观上，可以在初始化阶段通过检测$\hat{\alpha}_{b_{k+1}}^{b_k}$、$\hat{\beta}_{b_{k+1}}^{b_k}$的变化量，剔除小加速度运动。仅当窗口内IMU测量包含足够激励时，才启动初始化流程。

加速度零偏在初始化阶段很难标定，因为小旋转运动下加速度通常与重力耦合。为分析运动过程中加速度零偏的可观测性，本文设计了如下仿真实验：

仿真环境中，空中机器人做加速运动，旋转程度各不相同；加速度零偏恒定为$[0.1,0.1,0.1]\ \text{m·s}^{-2}$，噪声标准差范围为$0.01\sim0.03\ \text{m·s}^{-2}$；窗口内保持15帧空间分离帧；不加入图像噪声，即视觉结构完全准确；同时忽略陀螺仪零偏与噪声，排除其影响。

在所提框架中标定加速度零偏时，可参照式(4)的步骤，将位置与速度约束$\hat{\alpha}_{b_{k+1}}^{b_k}$、$\hat{\beta}_{b_{k+1}}^{b_k}$关于加速度零偏线性化，再将加速度零偏代入式(6)。加速度零偏的标定结果如图3(a)所示：横轴为窗口内三个轴的平均旋转角度，纵轴为标定零偏的误差大小。从图中可以看出，若要在短初始化流程内完全标定加速度零偏，至少需要30度的旋转。实际场景中，受机器人平台动力学约束，初始阶段很难完成如此剧烈的旋转运动。

另一组仿真测试了忽略加速度零偏时视觉惯性对齐的性能，仿真中加入了图像噪声（标准差0.5像素）、陀螺仪零偏（$[0.003,0.02,0.08]\ \text{rad·s}^{-1}$）与陀螺仪噪声（标准差$0.0024\ \text{rad·s}^{-1}$）。尺度误差随加速度零偏的变化如图3(b)所示：横轴为加速度零偏大小，纵轴为尺度的百分比误差。在该范围内，加速度对尺度的影响呈线性关系；若可接受10%的尺度误差，算法可容忍的加速度零偏上限为$0.3\ \text{m·s}^{-2}$，而该数值远超普通IMU的典型零偏水平。因此忽略加速度零偏不会对初始化结果造成显著影响。

![输入图片说明](picture/202608250934.png)

> 图：(a) 横轴为初始化阶段的平均旋转角度，纵轴为不同测量噪声下加速度零偏的估计误差。可见除非运动包含足够旋转，否则很难区分加速度零偏；(b) 横轴为不同加速度零偏大小，纵轴为忽略加速度零偏时算法的尺度估计误差。可见有限的加速度零偏不会严重破坏算法性能，若可接受10%的初始尺度误差，算法可承受的加速度零偏上限可达$0.3\ \text{m/s}^2$。

从仿真结果可知，除非有足够的旋转激励，否则很难将加速度零偏与重力区分开，而实际中受平台动力学约束很难满足该条件。忽略加速度零偏不会对初始化结果产生显著负面影响，因此本文将加速度零偏的估计留到后续非线性优化阶段处理。





### 陀螺仪零偏bg的求解  
这一部分的内容对应于 VINS-Mono 代码 `initial_aligment.cpp` 中的 `solveGyroscopeBias()` 函数。  

solveGyroscopeBias() 就是非线性优化中的一次高斯-牛顿迭代。之所以就迭代一次，和vinsfusion单目IMU初始化的特性有关，前面介绍了vinsfusion单目IMU初始化追求速度，牺牲了一定的精度，整体初始化时间也就1-2秒左右，而陀螺仪偏置以D435i的BMI055为例也就1度每秒左右，在1-2秒的时间内影响有限，不用估计那么准也很难估计得比较准，后端的非线性优化也会进一步地优化陀螺仪偏置。所以就用了一次迭代这种线性方式较为快速求解出陀螺仪偏置，也相当于作为后面非线性优化的一个初值。    


在 solveGyroscopeBias() 里，直接求解的是陀螺仪偏置误差，而不是直接求解陀螺仪偏置，这个需要注意。因为 IMU 预积分量是在某个假设的陀螺仪偏置下积分出来的常量，它对陀螺仪偏置的依赖只能用一阶雅可比来近似修正。这个雅可比 J = ∂γ/∂bg 描述的是"陀螺仪偏置变化一点点，预积分转一点点"，天然只能作用在增量δbg上，所以方程只能解出误差量，不可能直接解出陀螺仪偏置本身。   
我们直觉上觉得，IMU估计的角度和视觉估计的角度一对比，作差，根据差值可以直接计算得到陀螺仪的偏置了，其实不是的，因为差值和陀螺仪偏置的关系不是简单的线性关系，而是非线性关系，如果只考虑绕一个固定轴旋转，坐标系不变化，陀螺仪偏置也是常量，确实可以直接这么算，但三维姿态不是普通向量相加，而是在SO(3)上进行旋转复合。偏置位于一系列 SO(3) 指数映射和旋转乘积内部，不能简单构造一个关于绝对偏置的精确线性方程。VINS-Fusion 采用误差状态的一阶线性化，把问题变成一个3维线性最小二乘问题，计算量很小。  
陀螺仪偏置的初始值由 VINS-Fusion 的状态初始化代码设置为零:```Bgs[i].setZero();```在Estimator::clearState()函数里；solveGyroscopeBias() 在这个零偏线性化点上求修正量，因此第一次求出的δbg实际上就是陀螺仪偏置的初始估计。    

熟悉IMU预积分的人是清楚这个预积分旋转对陀螺仪零偏的雅可比的，因为优化时陀螺仪偏置会作为优化变量进行更新，更新后为了不重新积分，就通过雅可比快速更新得到新的预积分量，包括旋转，速度和位置。这里是把这个预积分旋转对陀螺仪零偏的雅可比反过来用了，根据旋转预积分的残差反过来更新陀螺仪零偏了。  

直接求绝对偏置也不是理论上不可能，但通常需要：

    每次改变偏置后重新进行 IMU 积分；
    构造非线性旋转残差；
    使用 Gauss-Newton、Levenberg-Marquardt 等迭代求解。

但还是如前面所说，vinsfusion单目初始化追求速度，牺牲一定的精度，1-2秒的初始化时间，基本D435i相机稍微简单移动一下初始化就完成了，偏置估计得很准比较难也不是很有必要，影响也不大。


VI-ORB-SLAM的单目IMU初始化求解陀螺仪零偏时就用了高斯牛顿法求解。但VI-ORB-SLAM需要15秒完成初始化，和vinsfusion的对比就很明显了。  

VI-ORB-SLAM的论文Visual-Inertial Monocular SLAM with Map Reuse(vins-mono的初始化论文里就有说有参考这篇论文)里有说:   
A. 陀螺仪偏置估计

仅根据两个连续关键帧的已知姿态，就可以估计陀螺仪偏置。假设偏置变化可以忽略不计，我们优化一个恒定偏置 $b_g$，使得对于所有连续关键帧对，陀螺仪积分得到的相对旋转与 ORB-SLAM 计算得到的相对旋转之间的差异最小：

$$
\underset{b_g}{\operatorname{arg\,min}}
\sum_{i=1}^{N-1}
\left\|
\operatorname{Log}\left(
\left(\Delta R_{i,i+1}\operatorname{Exp}\left(J_{\Delta R}^{g}b_g\right)\right)^{T}
R_{WB}^{i+1}R_{WB}^{i}
\right)
\right\|^{2}
\tag{9}
$$

其中，$N$ 表示关键帧的数量。$R_{WB}^{(\cdot)}=R_{WC}^{(\cdot)}R_{CB}$，它由 ORB-SLAM 计算得到的姿态 $R_{WC}^{(\cdot)}$ 和标定旋转矩阵 $R_{CB}$ 计算得到。$\Delta R_{i,i+1}$ 表示两个连续关键帧之间的陀螺仪积分结果。

我们使用零偏初值，通过高斯—牛顿法求解式（9）。类似表达式的解析雅可比矩阵可以在文献 [7] 中找到。




---

在视觉SFM结果和IMU预积分结果对齐里的四个操作里，和重力向量和世界系的确定相关的是这三个。    
(2) 求解重力向量、尺度及每一帧对应的速度  
(3) 重力向量的进一步优化(2自由度)  
(4) 基于重力向量得到重力对齐世界系   
下面将对这三个操作做进一步的说明 
 
### 重力向量和世界系的确定  

 **对于重力向量的估计，VINS-Fusion 单目 IMU 初始化时，initFirstIMUPose() 估计的重力向量粗略初值是给processIMU()里面刚开始在世界系下前向传播姿态速度位置用的(也就是把IMU预积分的值再积分得到世界系下的姿态速度位置)，processIMU()函数在前面双目IMU情形时有详细讲；真正的重力方向是在 VisualIMUAlignment() 中通过 LinearAlignment() 联合速度、尺度一起求出（和initFirstIMUPose()里的重力向量无关了注意，这个是和双目IMU确定重力向量不同的地方），并由 RefineGravity() 进一步细致优化，最后用 Utility::g2R(g) 将整个系统旋转到重力对齐的世界系。** 

这里注意一下initFirstIMUPose函数，在双目IMU初始化时，重力向量是在initFirstIMUPose函数里求出来的，但是在单目IMU初始化时，重力向量实际是在VisualIMUAlignment函数里求出的，initFirstIMUPose函数得到的重力向量并不影响VisualIMUAlignment函数的处理。initFirstIMUPose函数在双目IMU初始化和单目IMU初始化中的作用区别需要清楚。      

initFirstIMUPose会基于平均加速度设置Rs[0]，为初始化早期的processIMU()世界系状态传播和临时状态数组提供初始坐标方向，单目IMU初始化成功后，这些临时传播状态通常会被视觉—IMU对齐结果重新修正或覆盖，所以实际应该没有什么作用，单目IMU初始化时并没有用它里面的值，所以从功能上讲initFirstIMUPose在单目IMU初始化阶段没有起到实质作用，双目IMU初始化阶段是有作用的，单目IMU初始化阶段留着也没有影响，作者在单目IMU初始化时还留着运行initFirstIMUPose或许可能是代码上更统一一些。  

真正的重力向量、尺度和速度，都是在 VisualIMUAlignment 中通过线性超定方程重新解算出来的。 线性解算并不以 initFirstIMUPose 的结果作为初值或约束，因此不会受其结果好坏的影响。LinearAlignment 是闭式线性最小二乘解，不存在初值概念，不是迭代优化。 
`LinearAlignment` 内部把"每帧速度 $v_i$、c0 系下重力 $g^{c_0}$、尺度 $s$"组合成一个未知量向量 $x$，由 IMU 预积分约束 $\alpha, \beta$ 与视觉 SFM 给出的相对位姿，构造一个超定线性系统：  

$$
A \, x = b \quad\Rightarrow\quad x =  (A^T A)^{-1} A^T b \;(\text{ldlt 一次性求解})
$$

闭式解的输出只取决于 A,b 的内容，跟有没有初值完全无关——你给它任何初值，它都会算出同样的结果，也不会更快或更慢，因为它根本没有迭代步数这个概念。   

关于数值解和闭式解，可以参看下图中的解释，图片拍自《视觉惯性SLAM:理论与源码解析》    
![输入图片说明](picture/202605200919.png) 


所以重力向量的估计和重力对齐世界系的确定步骤如下

#### 一、重力向量粗估计(3自由度)：LinearAlignment

重力，速度，尺度之间的关系是线性关系。IMU 预积分的计算过程是非线性的，但在 `LinearAlignment` 中，通过把预积分结果 $(\alpha, \beta)$ 和旋转 $R$ 当作已知观测，待优化的 $(v, g, s)$ 以线性形式出现在方程中，从而构成了一个**线性最小二乘问题**，可以一次性闭式求解。



利用相邻帧之间的 IMU 预积分约束，构建一个线性最小二乘问题：

线性最小二乘问题的残差是两帧之间IMU预积分得到的位置和速度变化量，与优化变量（速度，重力，尺度）组成的估计值（位置估计值和速度估计值）之间的差  

$$
\text{位置约束：SFM总位移}=
\text{初速度位移}
-\text{重力位移}
+\text{IMU预积分位移}
$$
注意IMU预积分是包含重力的  

$$
\text{速度约束：相邻帧速度差}=\text{IMU预积分速度增量}-\text{重力速度增量}
$$

所以残差是
$$
\text{位置残差}=
\text{SFM总位移}
-\text{初速度位移}
+\text{重力位移}
-\text{IMU预积分位移}
$$

$$
\text{速度残差}=
\text{两帧实际速度差}
+\text{重力造成的速度增量}
-\text{IMU预积分速度增量}
$$

$$
\begin{bmatrix} \alpha_{b_kb_{k+1}} \\ \beta_{b_kb_{k+1}} \end{bmatrix}
= H \begin{bmatrix} v_{b_k} \\ v_{b_{k+1}} \\ g^{c_0} \\ s \end{bmatrix}
$$

其中：
- $\alpha, \beta$ 为 IMU 预积分得到的位置/速度增量
- 待估状态：每帧速度 $v_{b_k}$、参考坐标系 $c_0$ 下的重力 $g^{c_0}$（3维）、尺度 $s$（1维）
- 通过 SfM 提供的相邻帧相对位姿建立位置/速度的运动学方程

将所有相邻帧的约束堆叠，使用 LDLT 分解求解，得到 **初步的 3 维重力向量** $g^{c_0}$。


也就是下面图片展示的过程，下面图片截图自 VINS论文推导及代码解析  
图中写Cholesky分解是一个意思，LDLT是Cholesky分解的变种。  
![输入图片说明](picture/202607021215.png)


##### 关于为什么靠IMU预积分结果和SFM结果对齐可以恢复重力g  

因为预积分包含有重力影响，所以直接拿预积分轨迹和视觉真实轨迹去对比，**两者一定会产生一个抛物线（$\frac{1}{2}g \Delta t^2$）的偏差**。
正是利用这段偏差，通过多帧的数据联合列方程，反向解算出了这段偏差的源头——重力方向和大小（$g$），同时也顺便解出了被 SfM 丢失的尺度（$s$）。  


##### 为什么构建线性最小二乘时有了位置残差还弄个速度残差 

只构建位置残差不仅在数学上会导致方程数不足无法求解。  

数学角度：方程数与未知数的关系（系统会欠定）

我们可以理一下这个线性最小二乘问题中的**未知数**和**方程数**。
待优化的状态变量为：
$$ \chi_I = [v_{b_0}^{b_0}, v_{b_1}^{b_1}, \dots, v_{b_n}^{b_n}, g^{c_0}, s]^T $$
假设滑动窗口内有 $N$ 个关键帧：
*   **未知数数量**：$N$ 个关键帧的速度（$3N$ 个变量）+ 1个重力向量（3个变量）+ 1个尺度因子（1个变量） = **$3N + 4$ 个未知数**。

接下来看预积分提供的**约束方程**。相邻两帧（共 $N-1$ 对）之间可以构建预积分约束：
*   **如果只用位置残差（$\alpha$项）**：每一对相邻帧能提供 3 个维度的位置约束方程。总方程数为 **$3(N-1) = 3N - 3$**。
*   **结论**：未知数有 $3N + 4$ 个，但方程只有 $3N - 3$ 个。**方程数小于未知数，这是一个欠定问题，根本无法求解。**

为了让方程有唯一解（或最小二乘解），必须引入**速度残差（$\beta$项）**。速度预积分为每对相邻帧额外提供 3 个维度的约束。
*   **加入速度残差后**：总方程数变为 $3(N-1) + 3(N-1) = 6N - 6$。
*   只要 $6N - 6 \ge 3N + 4$ （即 $N \ge 4$），系统就变成了超定问题，可以通过线性最小二乘法求出唯一解。

> 上述从未知数和方程数的解释很合理，但是我个人目前还没有非常直观地理解为什么还要弄个速度残差，确实还没有很好理解，如果真让我自己去线性求解重力，尺度和速度，我可能很难想到去加上个速度残差。    

VINS-Fusion\vins_estimator\src\initial\initial_aligment.cpp
```
bool LinearAlignment(map<double, ImageFrame> &all_image_frame, Vector3d &g, VectorXd &x)
{
    int all_frame_count = all_image_frame.size();
    int n_state = all_frame_count * 3 + 3 + 1;

    MatrixXd A{n_state, n_state};
    A.setZero();
    VectorXd b{n_state};
    b.setZero();

    map<double, ImageFrame>::iterator frame_i;
    map<double, ImageFrame>::iterator frame_j;
    int i = 0;
    for (frame_i = all_image_frame.begin(); next(frame_i) != all_image_frame.end(); frame_i++, i++)
    {
        frame_j = next(frame_i);

        MatrixXd tmp_A(6, 10);
        tmp_A.setZero();
        VectorXd tmp_b(6);
        tmp_b.setZero();

        double dt = frame_j->second.pre_integration->sum_dt;

        tmp_A.block<3, 3>(0, 0) = -dt * Matrix3d::Identity();
        tmp_A.block<3, 3>(0, 6) = frame_i->second.R.transpose() * dt * dt / 2 * Matrix3d::Identity();
        tmp_A.block<3, 1>(0, 9) = frame_i->second.R.transpose() * (frame_j->second.T - frame_i->second.T) / 100.0;     
        tmp_b.block<3, 1>(0, 0) = frame_j->second.pre_integration->delta_p + frame_i->second.R.transpose() * frame_j->second.R * TIC[0] - TIC[0];
        //cout << "delta_p   " << frame_j->second.pre_integration->delta_p.transpose() << endl;
        tmp_A.block<3, 3>(3, 0) = -Matrix3d::Identity();
        tmp_A.block<3, 3>(3, 3) = frame_i->second.R.transpose() * frame_j->second.R;
        tmp_A.block<3, 3>(3, 6) = frame_i->second.R.transpose() * dt * Matrix3d::Identity();
        tmp_b.block<3, 1>(3, 0) = frame_j->second.pre_integration->delta_v;
        //cout << "delta_v   " << frame_j->second.pre_integration->delta_v.transpose() << endl;

        Matrix<double, 6, 6> cov_inv = Matrix<double, 6, 6>::Zero();
        //cov.block<6, 6>(0, 0) = IMU_cov[i + 1];
        //MatrixXd cov_inv = cov.inverse();
        cov_inv.setIdentity();

        MatrixXd r_A = tmp_A.transpose() * cov_inv * tmp_A;
        VectorXd r_b = tmp_A.transpose() * cov_inv * tmp_b;

        A.block<6, 6>(i * 3, i * 3) += r_A.topLeftCorner<6, 6>();
        b.segment<6>(i * 3) += r_b.head<6>();

        A.bottomRightCorner<4, 4>() += r_A.bottomRightCorner<4, 4>();
        b.tail<4>() += r_b.tail<4>();

        A.block<6, 4>(i * 3, n_state - 4) += r_A.topRightCorner<6, 4>();
        A.block<4, 6>(n_state - 4, i * 3) += r_A.bottomLeftCorner<4, 6>();
    }
    A = A * 1000.0;
    b = b * 1000.0;
    x = A.ldlt().solve(b);
    double s = x(n_state - 1) / 100.0;
    ROS_DEBUG("estimated scale: %f", s);
    g = x.segment<3>(n_state - 4);
    ROS_DEBUG_STREAM(" result g     " << g.norm() << " " << g.transpose());
    if(fabs(g.norm() - G.norm()) > 0.5 || s < 0)
    {
        return false;
    }

    RefineGravity(all_image_frame, g, x);
    s = (x.tail<1>())(0) / 100.0;
    (x.tail<1>())(0) = s;
    ROS_DEBUG_STREAM(" refine     " << g.norm() << " " << g.transpose());
    if(s < 0.0 )
        return false;   
    else
        return true;
}
```


#### 二、重力进一步优化(2自由度)（联合速度与尺度）：RefineGravity 

这种重力粗估计然后再细调重力方向，也是参考了VI-ORB-SLAM里的初始化，VI-ORB-SLAM的初始化步骤前面有介绍，VI-ORB-SLAM初始化的第二步和第三步是:  
②在不考虑加速度计Bias的情况下，基于预积分算法和纯视觉信息构建融合尺度信息、重力向量的运动约束方程组，求解方程组对尺度信息和重力向量进行初步估计；  
③在第二步运动约束方程组中加入加速度计Bias和重力细化项重新求解，获得加速度计Bias估计值以及细化后的尺度信息和重力向量；

回到vinsfusion，RefineGravity这一步的残差项也还是前面的位置残差和速度残差，只是线性最小二乘变为了非线性最小二乘，需要迭代求解了。    

##### 为什么需要 `RefineGravity`？

在执行 `RefineGravity` 之前，系统首先通过 `LinearAlignment` 求解出了初步的重力向量 $g$、单目尺度 $s$ 以及各帧的 IMU 速度 $v$。
*   `LinearAlignment` 的局限性：在初步的线性对齐中，为了将系统构造成一次性可以求解的线性方程组（$Ax=b$），系统将重力 $g$ 直接当成了一个完全自由的 3 维向量 $(g_x, g_y, g_z)$ 来估计。
*   物理规律约束：在实际物理世界中，重力的模长是一个先验已知的常量（由参数文件配置，默认值是 $G.norm() = 9.805 \text{ m/s}^2$）。因此，重力实际上受到 $|g| = 9.805$ 的球面约束，真正的自由度只有 2 个（即重力的方向）。

`LinearAlignment` 算出的初步重力 $g$ 几乎不可能刚好符合 $9.805$ 的模长要求，其引入的误差也会牵连到尺度 $s$ 和速度 $v$ 的准确性。因此，`RefineGravity` 的核心目的就是**引入重力模长约束，将重力降维至 2 个自由度，并以非线性迭代的方式重新精化重力、速度和尺度**。

所以注意在 RefineGravity 的整个优化迭代过程中，除了调整重力，它也同时在联合优化每一帧的速度（Velocity）和全局的单目尺度（Scale）。这是因为在物理和数学位移预积分约束上，重力、速度和尺度是深度耦合的。如果你只单独修改重力的方向，原本平衡的预积分方程就会立刻被打破，因此必须对这三者进行完整的闭环联合优化。  


##### RefineGravity步骤  
由于重力加速度的模长是物理常数（通过配置文件 `G.norm()` 读取，默认为 9.805 m/s²，可以自己在yaml文件根据自己当地实际的重力加速度来修改），重力向量实际上只有2 个自由度——即它的方向。因此采用切空间参数化来高效求解。


1.   **固定模长约束**  

将上一轮估计的重力向量归一化为单位方向向量，然后重新赋予标准模长：

$$g_{\text{dir}} = \frac{g_{\text{上一轮}}}{\|g_{\text{上一轮}}\|}, \quad g = 9.805 \times g_{\text{dir}}$$

或者合并表示为：

$$g = G.\text{norm}() \times \frac{g_{\text{上一轮}}}{\|g_{\text{上一轮}}\|}$$

效果：无论上一轮算出的重力模长是多少（可能是 9.5 或 10.2 m/s²），都统一校正为物理常数 9.805，只优化方向。


2.  **切空间参数化（降维到 2 自由度）** 

在单位球面点 $g_{\text{dir}}$ 处构造切平面，通过 `TangentBasis` 函数生成两个正交基向量 $b_1, b_2$。将重力修正量投影到这个二维切空间。    
$b_1$ 是"参考向量 `tmp` 在垂直于 $g_0$ 的平面上的投影方向"，$b_2$ 是"通过右手叉乘自动生成的与 $b_1$ 正交的方向"，两者共同构成了 $g_0$ 所在单位球面切平面的标准正交基。参考向量 tmp = [0,0,1] 的选择是一个工程约定。  

$$g = 9.805 \times g_{\text{dir}} + b_1 w_1 + b_2 w_2$$

这样，重力的优化问题从 3 维降至 2 维，只需估计两个标量参数 $w_1, w_2$，模长约束自动满足。

几何意义：
- $g_{\text{dir}}$ 是当前估计的重力方向（球面上的一个点）
- $b_1, b_2$ 张成该点处的切平面（局部线性空间）
- $w_1, w_2$ 是沿切平面方向的微小修正量

![输入图片说明](picture/202607031109.png)  

3.  **迭代优化流程** 

将上述参数化代入 IMU 预积分约束构建的线性方程组，执行 4 轮迭代优化（代码中 `for(int k=0; k<4; k++)`）：

每轮迭代步骤：  
(1) 构建方程：用当前的 $g_{\text{dir}}, b_1, b_2$ 重新计算雅可比矩阵，建立关于 $w_1, w_2$（以及速度、尺度）的线性方程组

(2) 求解增量：由于系数矩阵 $A$（即 $A^{T}A$）是对称正定的，通过LDLT 分解求解 $A x = b$，从中取出重力增量 $\Delta w_1, \Delta w_2$

(3) 更新并归一化重力：代码中在一行内完成"施加增量 → 归一化方向 → 重新固定模长"：
```cpp
// dg = x.segment<2>(n_state - 3); 即 [Δw1, Δw2]
// lxly = [b1, b2]，切平面基底矩阵
g0 = (g0 + lxly * dg).normalized() * G.norm();
//     └─ 施加切空间增量 ─┘ └─取方向─┘  └─固定模长─┘
```
等价于：$g \leftarrow \dfrac{g_{\text{dir}} + b_1 \Delta w_1 + b_2 \Delta w_2}{\|\,g_{\text{dir}} + b_1 \Delta w_1 + b_2 \Delta w_2\,\|} \times G.\text{norm}()$

(4) 更新切空间：基于新的 $g_{\text{dir}} = g_0 / \|g_0\|$，下一轮循环重新调用 `TangentBasis` 生成新的 $b_1, b_2$，再回到 (1)

为什么需要迭代呢，因为重力被约束在单位球面流形上，切平面只是局部线性近似。每次更新后重力方向改变，需要重新构造新的切空间，通过多次迭代逐步逼近球面上的最优解。


4.  **输出结果** 

经过迭代精化，最终得到：
-  方向精确：满足 IMU 预积分约束
-  模长固定：严格等于 9.805 m/s²（物理常数）
-  联合优化：同步更新了各帧速度和单目尺度，确保整个系统的物理一致性





##### RefineGravity重新构建的线性方程组和LinearAlignment中构建的线性方程组的区别     

 1. 待优化的状态变量维度不同（降维）
*   在 `LinearAlignment` 中（初次对齐）：
    状态变量为 $\mathbf{x} = [\mathbf{v}_0^T, \mathbf{v}_1^T, \dots, \mathbf{v}_n^T, \mathbf{g}^T, s]^T$。
    这里重力 $\mathbf{g}$ 是一个不受约束的3维向量 ($g_x, g_y, g_z$)。
    因此，假设有 $N$ 帧，线性方程组矩阵 $A$ 的维度是 $(3N + 3 + 1) \times (3N + 3 + 1)$。
*   在 `RefineGravity` 中（重力精化）：
    重力已经被参数化为切平面上的两个正交基的权重，即 $g = g_0 + b_1 w_1 + b_2 w_2$。
    此时的状态变量变成了 $\mathbf{x} = [\mathbf{v}_0^T, \mathbf{v}_1^T, \dots, \mathbf{v}_n^T, w_1, w_2, s]^T$。
    这里的未知数变成了 $w_1, w_2$ 这 2个标量。
    因此，线性方程组矩阵 $A$ 的维度缩小为 $(3N + 2 + 1) \times (3N + 2 + 1)$。

 2. 构建方程时的雅可比（Jacobian）矩阵发生了变化
虽然残差方程的来源完全一样（都是基于 IMU 预积分公式中位移和速度与重力、尺度的关系）：
$$ \Delta \mathbf{p} = \dots + \frac{1}{2} \mathbf{g} \Delta t^2 $$

*   在 `LinearAlignment` 构建 $A$ 和 $b$ 时，由于直接对 3 维的 $\mathbf{g}$ 求导，其关于重力的雅可比矩阵模块直接就是 $\frac{1}{2} \Delta t^2 \cdot \mathbf{I}_{3\times3}$ 等系数。
*   在 `RefineGravity` 构建新的 $A$ 和 $b$ 时，由于是对标量 $w_1, w_2$ 求偏导，根据链式法则，原来的雅可比矩阵需要乘上切平面的基底矩阵 $[b_1, b_2]$（代码中的 `lx, ly`）。这不仅仅是少了一列，而是与重力相关的系数块被映射到了 $b_1$ 和 $b_2$ 这两个特定方向上。

 3. 一次求解 vs 迭代求解
*   `LinearAlignment` 是一次性线性求解：因为它把重力当成 3 维独立变量，系统是完全线性的，直接 `x = A.ldlt().solve(b)` 即可得到结果。
*   `RefineGravity` 是一个非线性的迭代过程：尽管名字里有 Linear，但因为重力被约束在球面上，这是一个非线性流形（Manifold）。我们在切平面 $[b_1, b_2]$ 上建立的只是局部的线性化近似。
    因此，`RefineGravity` 中不仅会重新构建线性方程，而且在代码中通常会循环重建并求解 4 次。每一次求解出 $w_1, w_2$ 后，更新 $g_0$，由于 $g_0$ 方向变了，切平面的基底 $b_1, b_2$ 也会随之改变，下一轮循环必须用新的基底再次重新推导并构建全新的矩阵 $A$ 和 $b$。

 总结
`RefineGravity` 中的线性方程组和 `LinearAlignment` 同宗同源（都利用相邻两帧的 IMU 预积分方程构造残差），但在代码实现层面，它是每次带入全新的 2 维重力参数化模型，从零开始重新计算雅可比并累加出来的全新方程组，而不是复用 `LinearAlignment` 的矩阵内存或数据。

##### 关于为什么LinearAlignment里面是直接求一次闭式解而RefineGravity却要迭代求多次闭式解  

LinearAlignment里面就是一个单纯的线性最小二乘问题，所以可以直接一次求闭式解。  

RefineGravity 需要迭代是因为引入了流形（非线性）约束，本质上是个非线性最小二乘问题了。  

非线性最小二乘（包括高斯-牛顿法、列文伯格-马夸尔特法，以及文档里针对流形的优化方法）的数值求解过程，其最核心的本质就是：化非线性为线性，通过一次又一次地构建并求解线性最小二乘的闭式解，最终一步步逼近非线性问题的全局最优解。    

整个非线性优化过程，就是在一遍又一遍地重复：“线性化近似 → 求解一个线性最小二乘的闭式解（拿到增量） → 更新状态 → 重新线性化近似” 的循环，直到最后算出的增量小到可以忽略不计（收敛）。 

只是这个简单的非线性优化作者没有用ceres来实现，而是直接自己手写实现的，所以看着似乎有些陌生，但是本质还是如此。   

VINS-Fusion\vins_estimator\src\initial\initial_aligment.cpp  
```
void RefineGravity(map<double, ImageFrame> &all_image_frame, Vector3d &g, VectorXd &x)
{
    Vector3d g0 = g.normalized() * G.norm();
    Vector3d lx, ly;
    //VectorXd x;
    int all_frame_count = all_image_frame.size();
    int n_state = all_frame_count * 3 + 2 + 1;

    MatrixXd A{n_state, n_state};
    A.setZero();
    VectorXd b{n_state};
    b.setZero();

    map<double, ImageFrame>::iterator frame_i;
    map<double, ImageFrame>::iterator frame_j;
    for(int k = 0; k < 4; k++)
    {
        MatrixXd lxly(3, 2);
        lxly = TangentBasis(g0);
        int i = 0;
        for (frame_i = all_image_frame.begin(); next(frame_i) != all_image_frame.end(); frame_i++, i++)
        {
            frame_j = next(frame_i);

            MatrixXd tmp_A(6, 9);
            tmp_A.setZero();
            VectorXd tmp_b(6);
            tmp_b.setZero();

            double dt = frame_j->second.pre_integration->sum_dt;


            tmp_A.block<3, 3>(0, 0) = -dt * Matrix3d::Identity();
            tmp_A.block<3, 2>(0, 6) = frame_i->second.R.transpose() * dt * dt / 2 * Matrix3d::Identity() * lxly;
            tmp_A.block<3, 1>(0, 8) = frame_i->second.R.transpose() * (frame_j->second.T - frame_i->second.T) / 100.0;     
            tmp_b.block<3, 1>(0, 0) = frame_j->second.pre_integration->delta_p + frame_i->second.R.transpose() * frame_j->second.R * TIC[0] - TIC[0] - frame_i->second.R.transpose() * dt * dt / 2 * g0;

            tmp_A.block<3, 3>(3, 0) = -Matrix3d::Identity();
            tmp_A.block<3, 3>(3, 3) = frame_i->second.R.transpose() * frame_j->second.R;
            tmp_A.block<3, 2>(3, 6) = frame_i->second.R.transpose() * dt * Matrix3d::Identity() * lxly;
            tmp_b.block<3, 1>(3, 0) = frame_j->second.pre_integration->delta_v - frame_i->second.R.transpose() * dt * Matrix3d::Identity() * g0;


            Matrix<double, 6, 6> cov_inv = Matrix<double, 6, 6>::Zero();
            //cov.block<6, 6>(0, 0) = IMU_cov[i + 1];
            //MatrixXd cov_inv = cov.inverse();
            cov_inv.setIdentity();

            MatrixXd r_A = tmp_A.transpose() * cov_inv * tmp_A;
            VectorXd r_b = tmp_A.transpose() * cov_inv * tmp_b;

            A.block<6, 6>(i * 3, i * 3) += r_A.topLeftCorner<6, 6>();
            b.segment<6>(i * 3) += r_b.head<6>();

            A.bottomRightCorner<3, 3>() += r_A.bottomRightCorner<3, 3>();
            b.tail<3>() += r_b.tail<3>();

            A.block<6, 3>(i * 3, n_state - 3) += r_A.topRightCorner<6, 3>();
            A.block<3, 6>(n_state - 3, i * 3) += r_A.bottomLeftCorner<3, 6>();
        }
            A = A * 1000.0;
            b = b * 1000.0;
            x = A.ldlt().solve(b);
            VectorXd dg = x.segment<2>(n_state - 3);
            g0 = (g0 + lxly * dg).normalized() * G.norm();
            //double s = x(n_state - 1);
    }   
    g = g0;
}
```

RefineGravity的步骤说明也可以看看马朝伟的《vins-mono详解》pdf，下面截图自马朝伟的《vins-mono详解》。  
![输入图片说明](picture/202607021440.png)

![输入图片说明](picture/202607031059.png)

#### 三、确定重力对齐世界系并将滑窗里各帧的位置，速度，姿态都转到重力对齐世界系下  

经过上面的计算后，目前得到的重力g，滑窗里各帧的位置，速度，姿态都是在滑窗里的第0图像帧的相机坐标系$c_0$下的值。  
崔华坤的VINS论文推导及代码解析里也是这么说的。    
![输入图片说明](picture/202609060849.png)  

那么我现在需要做的就是基于$c_0$系下的重力 $g^{c_0}$ 和当前滑窗中的第0帧对应的IMU坐标系x轴的水平投影，确定出我们的重力对齐世界系，然后把滑窗里各帧的位置，速度，姿态都转到重力对齐世界系下。  
这也就对应着下面这段代码  
VINS-Fusion\vins_estimator\src\estimator\estimator.cpp的Estimator::visualInitialAlign()函数里 
```
    Matrix3d R0 = Utility::g2R(g);
    double yaw = Utility::R2ypr(R0 * Rs[0]).x();
    R0 = Utility::ypr2R(Eigen::Vector3d{-yaw, 0, 0}) * R0;
    g = R0 * g;
    //Matrix3d rot_diff = R0 * Rs[0].transpose();
    Matrix3d rot_diff = R0;
    for (int i = 0; i <= frame_count; i++)
    {
        Ps[i] = rot_diff * Ps[i];
        Rs[i] = rot_diff * Rs[i];
        Vs[i] = rot_diff * Vs[i];
    }
    ROS_DEBUG_STREAM("g0     " << g.transpose());
    ROS_DEBUG_STREAM("my R0  " << Utility::R2ypr(Rs[0]).transpose()); 
```
这段代码其实在单目IMU一节刚开头就详细讲过了，因为它直接涉及到了单目IMU初始化时重力对齐世界系的x轴方向的确定。  
这里再写一遍：  
g2R(g)函数得到的R0就是滑窗里的第0图像帧的相机坐标系在重力对齐世界系下的旋转(偏航消为0，也就是此时R0对应的重力对齐世界系的x轴由第0图像帧的相机坐标系的x轴的水平面投影决定)，R0* Rs[0]就是滑窗里的第0图像帧所对应的imu坐标系在重力对齐世界系下的旋转，然后再把R0* Rs[0]的偏航消为0，此时重力对齐世界系的x轴由第0图像帧所对应的imu坐标系的x轴的水平面投影决定。（因为重力对齐世界系不管怎么转偏航都还是重力对齐世界系，所以里面经历了两次消偏航的操作没啥问题，保证最后一次消偏航为0是对着第0图像帧所对应的imu坐标系的x轴的水平面投影就行）

g = R0 * g;就是把原本滑窗里的第0图像帧的相机坐标系下重力向量的值转为重力对齐世界系下重力向量的值，因为R0就是滑窗里的第0图像帧的相机坐标系在重力对齐世界系下的旋转。  

在 Rs[i] = rot_diff * Rs[i]; 这里，对于Rs[0]，其更新后的Rs[0]的偏航肯定是0，为什么呢，因为```double yaw = Utility::R2ypr(R0 * Rs[0]).x();R0 = Utility::ypr2R(Eigen::Vector3d{-yaw, 0, 0}) * R0;```这里已经提前演算一遍了，通过旋转R0也就是rot_diff的偏航保证rot_diff * Rs[0]后更新的Rs[0]的偏航一定是0。  

注意这里g2R函数后面的两句，和双目IMU情形时initFirstIMUPose函数里的情况一样，它不是多余的。    

```
    double yaw = Utility::R2ypr(R0 * Rs[0]).x();
    R0 = Utility::ypr2R(Eigen::Vector3d{-yaw, 0, 0}) * R0;
```
因为g2R函数里面把偏航消为0运行的是下面这段代码，initFirstIMUPose函数再调用了g2R函数后又运行了一遍一模一样的，但是注意这里visualInitialAlign()函数里调用了g2R函数后再运行的是double yaw = Utility::R2ypr(R0 * Rs[0]).x()，和double yaw = Utility::R2ypr(R0).x();是不一样的，是起到了实际作用的，是让重力对齐世界系的x轴和初始化成功时当前滑窗中的第0帧对应的IMU坐标系x轴的水平面投影方向一致的关键一步。  
```
    double yaw = Utility::R2ypr(R0).x();
    R0 = Utility::ypr2R(Eigen::Vector3d{-yaw, 0, 0}) * R0;
```


这段代码整个过程就是，得到 $c_0$ 系下的重力 $g^{c_0}$ 后，在 `visualInitialAlign()` 中通过 `Utility::g2R(g)` 计算一个旋转矩阵 $R_0$，将 $g^{c_0}$ 旋转到重力对齐世界坐标系 z 轴 $(0,0,1)$ 方向，再确定重力对齐世界系x轴方向，让重力对齐世界系的x轴和初始化成功时当前滑窗中的第0帧对应的IMU坐标系x轴的水平面投影方向一致。从此重力固定为 $(0, 0, 9.805)$(假设重力大小是9.805时)，整个滑动窗口所有图像帧的位置速度姿态被转到到重力对齐的世界系下。



### 总结

上述步骤(包括求解陀螺仪零偏，线性最小二乘求解速度，重力，尺度)的核心函数定义都在vins_estimator/src/initial/initial_aligment.cpp里(重力对齐世界系的确定不在这里面)，initial_aligment.cpp也是initial文件夹里面的核心代码文件，主要功能是实现视觉（Visual）与惯性（IMU）数据的对齐，目的是通过已有的视觉 SFM 结果（即相机轨迹）来估计 IMU 的初始状态同时恢复视觉尺度，求解的变量包括：陀螺仪偏置 、速度、重力向量以及尺度因子。  

VINS-Fusion 单目 IMU 初始化时，对于重力向量的估计，真正的重力向量是在 VisualIMUAlignment() 中通过 LinearAlignment() 联合速度、尺度一起求出（和initFirstIMUPose()里的重力向量无关了注意，这个是和双目IMU确定重力向量不同的地方），并由 RefineGravity() 进一步细致优化，最后用 Utility::g2R(g) 将整个系统旋转到重力对齐的世界系，再绕z轴旋转使得重力对齐世界系的x轴和初始化成功时当前滑窗中的第0帧对应的IMU坐标系x轴的水平面投影方向一致，得到最终的重力对齐世界系。    

## 参考资料  

VINS论文推导及代码解析 崔华坤  
VINS-Mono详解 马朝伟  
视觉惯性导航系统初始化方法综述 刘哲    
秦通2017 Robust initialization of monocular visual-inertial estimation on aerial robots （vins-mono初始化的论文）  
https://zhuanlan.zhihu.com/p/473227932    
VI-ORB-SLAM的论文 Visual-Inertial Monocular SLAM with Map Reuse    
ORBSLAM3的初始化论文 Inertial-only optimization for visual-inertial initialization    
Z. Yang and S. Shen, “Monocular visual–inertial state estimation with online initialization and camera–imu extrinsic calibration,” 2017.    

---

