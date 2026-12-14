# 环境部署
## librealsense和realsense2_camera
装librealsense(ubuntu18.04和ubuntu20.04都可以用下面命令)
```
sudo apt-key adv --keyserver keyserver.ubuntu.com --recv-key F6E65AC044F831AC80A06380C8B3A55A6F3EFCDE || sudo apt-key adv --keyserver hkp://keyserver.ubuntu.com:80 --recv-key F6E65AC044F831AC80A06380C8B3A55A6F3EFCDE
sudo add-apt-repository "deb https://librealsense.intel.com/Debian/apt-repo $(lsb_release -cs) main" -u
sudo apt-get install librealsense2-dkms
sudo apt-get install librealsense2-utils
sudo apt-get install librealsense2-dev
sudo apt-get install librealsense2-dbg
```

装realsense2_camera，ubuntu18.04上用下面命令
```
sudo apt-get install ros-melodic-realsense2-camera
```
ubuntu20.04上用下面命令

```
sudo apt-get install ros-noetic-realsense2-camera
```



## kalibr docker
安装docker
（sudo apt-get update）

sudo apt-get install docker （Ubuntu上安装docker）

sudo apt install docker.io

首先拉取docker的时候应该是拉取的

```
sudo docker pull stereolabs/kalibr:kinetic  注意是kinetic的，因为你运行的那个脚本就是启动的这个，它发现没有就会给你重新pull，当然很快。
```

```
touch run_kalibr.sh  新建一个run_kalibr.sh
```
里面填充进

```
#!/bin/sh

data_dir=$1

if [ ! -d "$data_dir" ]; then
  echo "data directory does not exist: $data_dir"
  exit 1
fi

xhost +local:root;
docker run -it -e DISPLAY -e QT_X11_NO_MITSHM=1 -v /tmp/.X11-unix:/tmp/.X11-unix:rw -v $data_dir:/root/data stereolabs/kalibr:kinetic /bin/bash -c "cd /root/data; /bin/bash"
xhost -local:root;
```
赋予权限
```
chmod +x run_kalibr.sh
```
然后 ./run_kalibr.sh 是你要和docker内部的~/data文件夹进行挂载的本地文件夹，后面bag包 yaml文件都放到这个文件夹里面，标定完成生成的文件也是在这个文件夹里面，因为是挂载的嘛，所以在本地ubuntu上就可以看到，很方便。

```
sudo ./run_kalibr.sh /home/maxi/for_kalibr_docker
```

## IMU标定环境部署
可参考： https://blog.csdn.net/fang794735225/article/details/92804030
首先需要全局安装ceres库，code_imus依赖ceres
因为我之前装过ceres了（之前部署vins_fusion的时候装的），所以这里不用单独装了。
附上我之前弄vins-fusion装ceres的操作命令

```
sudo apt-get install liblapack-dev libsuitesparse-dev libcxsparse3 libgflags-dev libgoogle-glog-dev libeigen3-dev libgtest-dev

git clone https://gitee.com/maxibooksiyi/ceres-solver.git   因为网络原因改为自己的Gitee仓库链接
cd ceres-solver/
mkdir build
cd build
cmake ..
make      这一步NX上可能要编译两个小时,不同的平台可能不一样
sudo make install
```
imu_utils下载地址为：https://github.com/gaowenliang/imu_utils
code_utils下载地址为： https://github.com/gaowenliang/code_utils
由于imu_utils 依赖 code_utils，所以先把code_utils放在工作空间的src下面，进行编译。然后再将imu_utils放到src下面，再编译。否则会报错。
先装 code_utils
进入到工作空间的src文件夹下，git clone https://github.com/gaowenliang/code_utils 
然后回到工作空间目录下catkin_make编译
![输入图片说明](picture/gitee/2a9ad1120913f8127a6c.png "屏幕截图.png")

catkin_make编译会出现如下的报错

```
sumpixel_test.cpp:2:24: fatal error: backward.hpp:No such file or directory
```

解决方法是： 在code_utils下面找到sumpixel_test.cpp，修改#include "backward.hpp"为 #include “code_utils/backward.hpp”，再编译。
![输入图片说明](picture/gitee/b513ecdf9217ec6ae65d.png "屏幕截图.png")
也就是改这里
![输入图片说明](picture/gitee/1ef748bcab3acf37e5da.png "屏幕截图.png")
改成这样
![输入图片说明](picture/gitee/c3ac99820029db6fac7c.png "屏幕截图.png")
然后再去catkin_make就OK了
![输入图片说明](picture/gitee/eaccf7cc2550c9b1f6c4.png "屏幕截图.png")

若出现如下报错（在ubuntu20.04上，ubuntu18.04上没有下面这些报错）

```
code_utils/include/code_utils/backward.hpp:216:12: fatal error: elfutils/libdw.h: No such file or directory
  216 | #  include <elfutils/libdw.h>

```
运行下面命令，并可能需要重启（参考https://blog.csdn.net/weixin_46398948/article/details/120544589）
```
sudo apt-get install libdw-dev
```

如果出现如下报错
```
error: ‘integer_sequence’ is not a member of ‘std’
```
参考博客：https://blog.csdn.net/hitljy/article/details/109451706
修改cmake 将设置c++标准的
```
set(CMAKE_CXX_FLAGS "-std=c++11")
```

替换为
```
set(CMAKE_CXX_STANDARD 11)
```





然后git clone  imu_utils（git clone https://github.com/gaowenliang/imu_utils ） 并catkin_make  ，没有报错。



然后添加工作空间的路径
```
echo "source ~/imuCali_ws/devel/setup.bash" >> ~/.bashrc
source ~/.bashrc
```
![输入图片说明](picture/gitee/84a528cb11b41963540a.png "屏幕截图.png")


增加D435i的IMU标定launch
在/imu_utils/launch/文件夹下面添加一个D435i_imuCali.launch，内容如下：

```
<launch>
    <node pkg="imu_utils" type="imu_an" name="imu_an" output="screen">
        <param name="imu_topic" type="string" value= "/camera/imu"/>
        <param name="imu_name" type="string" value= "Realsense"/>
        <param name="data_save_path" type="string" value= "$(find imu_utils)/data/"/>
        <param name="max_time_min" type="int" value= "120"/>
        <param name="max_cluster" type="int" value= "100"/>
    </node>
</launch>
```
max_time_min：标定最短时长，可以自行更改，要比实际录制短，要不然不会停。
imu_name：标定生成的yaml文件就会是这个参数开头的，比如我的Realsense_imu_param.yaml
data_save_path：注意修改标定保存文件地址



# imu标定
不绝对，有时候可能用经验值
先录包
参考电子科大的文章：https://blog.csdn.net/qq_35616298/article/details/116190164

```
roslaunch realsense2_camera rs_camera_vins.launch
rosbag record -O D435i_imu /camera/imu
```

录完之后的命令应该是

```
roslaunch imu_utils D435i_imuCali.launch
rosbag play -r 400 D435i_imu.bag
```


两个小时的包录完了，大小500多M，注意这里/camera/imu话题是200hz发布的（因为录双目IMU包的时候用的launch文件发布的/camera/imu是200hz，所以这里继续200hz算了，原本是准备400hz的），不是400hz的，如果是400hz，估计就有一个多G了。
![输入图片说明](picture/gitee/07d3733951ecac96af18.png "屏幕截图.png")

然后我在/imu_utils/launch/文件夹下面新建一个D435i_imuCali.launch
![输入图片说明](picture/gitee/ffdd35196d15d3a8c314.png "屏幕截图.png")

```
<launch>
    <node pkg="imu_utils" type="imu_an" name="imu_an" output="screen">
        <param name="imu_topic" type="string" value= "/camera/imu"/>
        <param name="imu_name" type="string" value= "Realsense"/>
        <param name="data_save_path" type="string" value= "$(find imu_utils)/data/"/>
        <param name="max_time_min" type="int" value= "120"/>
        <param name="max_cluster" type="int" value= "100"/>
    </node>
</launch>

```
max_time_min：标定最短时长，可以自行更改，要比实际录制短，要不然不会停。
imu_name：标定生成的yaml文件就会是这个参数开头的，比如我的Realsense_imu_param.yaml
data_save_path：注意修改标定保存文件地址


```
roslaunch imu_utils D435i_imuCali.launch
rosbag play -r 400 D435i_imu.bag
```

bag包几秒钟就放完了
![输入图片说明](picture/gitee/20df4e164435f521eca4.png "屏幕截图.png")

然后去写在launch文件里面的标定文件的保存路径里面找对应生成的标定文件，根据名称找，名称也是launch文件里面设定的。比如我的launch文件，设定的名称就是Realsense，那最后生成的imu标定参数yaml文件的名称就是Realsense_imu_param.yaml,电子科大的imu标定博文里讲到这个细节了的。
https://blog.csdn.net/qq_35616298/article/details/116190164
![输入图片说明](picture/gitee/6c0418015089631c095d.png "屏幕截图.png")
其实这里面还有一些带有Realsense的txt文件也应该是相应生成的，但是我们这里就取那一个yaml文件应该就可以了。
![输入图片说明](picture/gitee/04d19e8512b5698c75f6.png "屏幕截图.png")
![](picture/gitee/9fbdf72eb6c142af8bcb.png "屏幕截图.png")

![输入图片说明](picture/gitee/3251dc4eaab93b6f9e4c.png "屏幕截图.png")

Realsense_imu_param.yaml

```
%YAML:1.0
---
type: IMU
name: Realsense
Gyr:
   unit: " rad/s"
   avg-axis:
      gyr_n: 1.5331156827140093e-03
      gyr_w: 1.6734607279923772e-05
   x-axis:
      gyr_n: 1.7139948789713553e-03
      gyr_w: 1.1872404761340387e-05
   y-axis:
      gyr_n: 1.7949272608742965e-03
      gyr_w: 2.8001576691956774e-05
   z-axis:
      gyr_n: 1.0904249082963760e-03
      gyr_w: 1.0329840386474158e-05
Acc:
   unit: " m/s^2"
   avg-axis:
      acc_n: 1.8278801197156819e-02
      acc_w: 5.1544773775343445e-04
   x-axis:
      acc_n: 1.5009164817463637e-02
      acc_w: 3.6657352105287161e-04
   y-axis:
      acc_n: 1.6419581658988144e-02
      acc_w: 4.0055529483383484e-04
   z-axis:
      acc_n: 2.3407657115018680e-02
      acc_w: 7.7921439737359689e-04
```


而我们只需要取里面的四个数
avg就是平均的意思，所以里面的含义很简单，每项之所以有四个，第一个是平均，后面三个是对应x y z三个轴的，我们只需要取角速度和加速度的里面平均部分的值就可以了，就是四个
![输入图片说明](picture/gitee/a9182aec62bdd4e4fa50.png "屏幕截图.png")

也是参考电子科大的文章这么选的 https://blog.csdn.net/qq_35616298/article/details/116190164
![输入图片说明](picture/gitee/31796d49d252e53aa72d.png "屏幕截图.png")


那我对应把我要进行双目IMU联合标定要用的imu.yaml改成下面这样，其实发现我标定出来的数据和电子科大标定出来的数据差不太多基本在一个数量级。
![输入图片说明](picture/gitee/414896f34d06b89f1054.png "屏幕截图.png")

这个imu.yaml将会在后面进行双目IMU联合标定的时候用到，是进行双目IMU联合标定所需要的四个文件中的一个。


# 双目标定

```
roslaunch realsense2_camera rs_camera_vins.launch
```
rs_camera_vins.launch内容如下
```
<launch>
  <arg name="serial_no"           default=""/>
  <arg name="usb_port_id"         default=""/>
  <arg name="device_type"         default=""/>
  <arg name="json_file_path"      default=""/>
  <arg name="camera"              default="camera"/>
  <arg name="tf_prefix"           default="$(arg camera)"/>
  <arg name="external_manager"    default="false"/>
  <arg name="manager"             default="realsense2_camera_manager"/>

  <arg name="fisheye_width"       default="640"/>
  <arg name="fisheye_height"      default="480"/>
  <arg name="enable_fisheye"      default="false"/>

  <arg name="depth_width"         default="640"/>
  <arg name="depth_height"        default="480"/>
  <arg name="enable_depth"        default="true"/>

  <arg name="infra_width"        default="640"/>
  <arg name="infra_height"       default="480"/>
  <arg name="enable_infra1"       default="true"/>
  <arg name="enable_infra2"       default="true"/>

  <arg name="color_width"         default="640"/>
  <arg name="color_height"        default="480"/>
  <arg name="enable_color"        default="true"/>

  <arg name="fisheye_fps"         default="30"/>
  <arg name="depth_fps"           default="30"/>
  <arg name="infra_fps"           default="30"/>
  <arg name="color_fps"           default="30"/>
  <arg name="gyro_fps"            default="200"/>
  <arg name="accel_fps"           default="250"/>
  <arg name="enable_gyro"         default="true"/>
  <arg name="enable_accel"        default="true"/>

  <arg name="enable_pointcloud"         default="false"/>
  <arg name="pointcloud_texture_stream" default="RS2_STREAM_COLOR"/>
  <arg name="pointcloud_texture_index"  default="0"/>

  <arg name="enable_sync"               default="true"/>
  <arg name="align_depth"               default="true"/>

  <arg name="publish_tf"                default="true"/>
  <arg name="tf_publish_rate"           default="0"/>

  <arg name="filters"                   default=""/>
  <arg name="clip_distance"             default="-2"/>
  <arg name="linear_accel_cov"          default="0.01"/>
  <arg name="initial_reset"             default="false"/>
  <arg name="unite_imu_method"          default="linear_interpolation"/>
  <arg name="topic_odom_in"             default="odom_in"/>
  <arg name="calib_odom_file"           default=""/>
  <arg name="publish_odom_tf"           default="true"/>
  <arg name="allow_no_texture_points"   default="false"/>
  <arg name="emitter_enable"   		default="false"/>

<!-- rosparam set /camera/stereo_module/emitter_enabled false -->
<rosparam>
  /camera/stereo_module/emitter_enabled: 0
</rosparam>

<rosparam if="$(arg emitter_enable)">
  /camera/stereo_module/emitter_enabled: 1
</rosparam>

  <group ns="$(arg camera)">
    <include file="$(find realsense2_camera)/launch/includes/nodelet.launch.xml">
      <arg name="tf_prefix"                value="$(arg tf_prefix)"/>
      <arg name="external_manager"         value="$(arg external_manager)"/>
      <arg name="manager"                  value="$(arg manager)"/>
      <arg name="serial_no"                value="$(arg serial_no)"/>
      <arg name="usb_port_id"              value="$(arg usb_port_id)"/>
      <arg name="device_type"              value="$(arg device_type)"/>
      <arg name="json_file_path"           value="$(arg json_file_path)"/>

      <arg name="enable_pointcloud"        value="$(arg enable_pointcloud)"/>
      <arg name="pointcloud_texture_stream" value="$(arg pointcloud_texture_stream)"/>
      <arg name="pointcloud_texture_index"  value="$(arg pointcloud_texture_index)"/>
      <arg name="enable_sync"              value="$(arg enable_sync)"/>
      <arg name="align_depth"              value="$(arg align_depth)"/>

      <arg name="fisheye_width"            value="$(arg fisheye_width)"/>
      <arg name="fisheye_height"           value="$(arg fisheye_height)"/>
      <arg name="enable_fisheye"           value="$(arg enable_fisheye)"/>

      <arg name="depth_width"              value="$(arg depth_width)"/>
      <arg name="depth_height"             value="$(arg depth_height)"/>
      <arg name="enable_depth"             value="$(arg enable_depth)"/>

      <arg name="color_width"              value="$(arg color_width)"/>
      <arg name="color_height"             value="$(arg color_height)"/>
      <arg name="enable_color"             value="$(arg enable_color)"/>

      <arg name="infra_width"              value="$(arg infra_width)"/>
      <arg name="infra_height"             value="$(arg infra_height)"/>
      <arg name="enable_infra1"            value="$(arg enable_infra1)"/>
      <arg name="enable_infra2"            value="$(arg enable_infra2)"/>

      <arg name="fisheye_fps"              value="$(arg fisheye_fps)"/>
      <arg name="depth_fps"                value="$(arg depth_fps)"/>
      <arg name="infra_fps"                value="$(arg infra_fps)"/>
      <arg name="color_fps"                value="$(arg color_fps)"/>
      <arg name="gyro_fps"                 value="$(arg gyro_fps)"/>
      <arg name="accel_fps"                value="$(arg accel_fps)"/>
      <arg name="enable_gyro"              value="$(arg enable_gyro)"/>
      <arg name="enable_accel"             value="$(arg enable_accel)"/>

      <arg name="publish_tf"               value="$(arg publish_tf)"/>
      <arg name="tf_publish_rate"          value="$(arg tf_publish_rate)"/>

      <arg name="filters"                  value="$(arg filters)"/>
      <arg name="clip_distance"            value="$(arg clip_distance)"/>
      <arg name="linear_accel_cov"         value="$(arg linear_accel_cov)"/>
      <arg name="initial_reset"            value="$(arg initial_reset)"/>
      <arg name="unite_imu_method"         value="$(arg unite_imu_method)"/>
      <arg name="topic_odom_in"            value="$(arg topic_odom_in)"/>
      <arg name="calib_odom_file"          value="$(arg calib_odom_file)"/>
      <arg name="publish_odom_tf"          value="$(arg publish_odom_tf)"/>
      <arg name="allow_no_texture_points"  value="$(arg allow_no_texture_points)"/>
    </include>
  </group>
</launch>



```


```
rosrun topic_tools throttle messages /camera/infra1/image_rect_raw 4.0 /infra_left
rosrun topic_tools throttle messages /camera/infra2/image_rect_raw 4.0 /infra_right
```
进入存放bag包的文件夹，打开终端，运行下面命令，所生成的bag包是在终端所对应的目录下面。

注意打开两个rqt_image_view同时查看两个摄像头的图像，保证标定板在两个摄像头图像里面
录包操作细节：
D435i静止，标定板移动
四个维度移动，前后左右上下及倾斜
```
rosbag record -O double_cam_20220223  /infra_left /infra_right 
```
然后把bag包复制到kalibr docker挂载的文件夹下

挂载目录下还需要准备好标定板对应的yaml文件。
我这里标定板对应的yaml文件是apriltags.yaml，apriltags.yaml内容是，这个得和自己具体的标定板对应

```
target_type: 'aprilgrid' #gridtype
tagCols: 6               #number of apriltags
tagRows: 6               #number of apriltags
tagSize: 0.022           #size of apriltag, edge to edge [m]
tagSpacing: 0.3          #ratio of space between tags to tagSize
#example: tagSize=2m, spacing=0.5m --> tagSpacing=0.25[-]
```
tagCols，tagRows，tagSize在标定板上会有标注。
注意一点，tagSpacing不是spacing的值，tagSpacing是spacing除以tagSize得到的值，所以我的这个apriltag标定板的tagSpacing=0.66/2.2=0.3
![输入图片说明](picture/gitee/c4a26e06c679ad59e958.png "屏幕截图.png")
![输入图片说明](picture/gitee/1618a30a6306163fa88d.png "屏幕截图.png")

也就是在进行双目标定前，挂载目录里面需要准备好两个文件，一个标定板的yaml文件，一个双目图像话题的录包。如下图所示（图片仅供参考，非同一次标定所需文件）。准备好这两个文件后就可以开始进行标定操作了。
![输入图片说明](picture/gitee/cfbe996f6b8a5db52224.png "屏幕截图.png")

在run_kalibr.sh的文件夹下运行下面命令，会进入docker内部终端。注意后面所跟路径/home/maxi/for_kalibr_docker需要和实际ubuntu下的路径相对应，不要简单复制命令。
```
sudo ./run_kalibr.sh /home/maxi/for_kalibr_docker
```
![](picture/gitee/8d25df6e7e053c1791b4.png "屏幕截图.png")

在docker内部终端参照下面格式运行命令
命令里的文件名要和实际我们给双目标定准备的两个文件的文件名对应，命令里的图像话题指录包的时候录的图像话题名称。

```
kalibr_calibrate_cameras --target 标定板yaml --bag 双目录包 --models pinhole-radtan pinhole-radtan --topics 双目图像话题一  双目图像话题二
```
如
```
kalibr_calibrate_cameras --target apriltags.yaml --bag double_cam_20220223.bag --models pinhole-radtan pinhole-radtan --topics /infra_left /infra_right
```


标定完会生成三个文件，一个pdf,一个yaml，一个txt（图片仅供参考，非同一次标定生成文件），txt文件里面包含有两个相机各自的内参和畸变参数，以及两个相机之间的外参（旋转矩阵平移矩阵，baseline那一项就是的，可以看出两个相机相距多少厘米）），pdf文件主要是看两个相机的重投影误差是否小于0.2来判断标定得是否OK，如果重投影误差比较大，需要重新进行录包标定。
![输入图片说明](picture/gitee/7df07069902450dcd91a.png "屏幕截图.png")
对生成的txt文件内容进行解析
cam0 cam1对应两个摄像头
distortion对应畸变参数
projection后面对应的是相机内参
baseline对应两个相机间的外参
```
Calibration results 
====================
Camera-system parameters:
	cam0 (/infra_left):
	 type: <class 'aslam_cv.libaslam_cv_python.DistortedPinholeCameraGeometry'>
	 distortion: [ 0.00343189 -0.00327331  0.00059708  0.00004207] +- [ 0.001176    0.0014647   0.00022429  0.00027802]
	 projection: [ 381.93657162  382.0298402   319.21049529  238.25252113] +- [ 0.60503446  0.59243133  0.32061246  0.36628071]
	 reprojection error: [0.000001, -0.000000] +- [0.048451, 0.046323]

	cam1 (/infra_right):
	 type: <class 'aslam_cv.libaslam_cv_python.DistortedPinholeCameraGeometry'>
	 distortion: [ 0.00251215 -0.00307099  0.00063965  0.00004046] +- [ 0.00131577  0.00189297  0.0002307   0.00027161]
	 projection: [ 382.11309995  382.16670834  319.14431114  238.0376555 ] +- [ 0.60276225  0.58313054  0.32002799  0.36529867]
	 reprojection error: [-0.000001, 0.000000] +- [0.043202, 0.044838]

	baseline T_1_0:
	 q: [ 0.00026502 -0.00012059 -0.0000319   0.99999996] +- [ 0.00070879  0.00100175  0.00010948]
	 t: [-0.04994446 -0.0000267   0.00011437] +- [ 0.00003126  0.0000298   0.00009121]



Target configuration
====================

  Type: aprilgrid
  Tags: 
    Rows: 6
    Cols: 6
    Size: 0.022 [m]
    Spacing 0.0066 [m]

```



在生成的pdf报告里面，两个相机的重投影误差都小于0.2才算可以。如下面两幅图所示。
![输入图片说明](picture/gitee/df813942e275e952b1b2.png "屏幕截图.png")
![输入图片说明](picture/gitee/e994309c4bc15cd0669a.png "屏幕截图.png")
# 双目IMU联合标定


```
roslaunch realsense2_camera rs_camera_vins.launch
```

```
rosrun topic_tools throttle messages /camera/infra1/image_rect_raw 20.0 /infra_left
rosrun topic_tools throttle messages /camera/infra2/image_rect_raw 20.0 /infra_right
rosrun topic_tools throttle messages /camera/imu 200.0 /imu
```

这次录包，标定板静止，D435i移动，四个维度移动，前后左右上下及倾斜
```
rosbag record -O imu_stereo_20220223.bag /infra_left /infra_right /imu
```

把bag包复制到kalibr docker挂载的目录下

进行双目IMU联合标定需要在挂载文件夹下限准备好四个文件 标定板的yaml文件 双目IMU录包  双目yaml文件  IMU的yaml文件
（图片仅供参考，非同一次标定所需文件） 
![输入图片说明](picture/gitee/616221a9fac208c343b6.png "屏幕截图.png")
标定板的yaml文件直接用双目标定时所用的标定板yaml文件也就是apriltags.yaml，双目yaml文件直接用刚才双目标定生成的yaml文件即可，不用任何改动，imu.yaml是取自IMU标定出的结果里的四个参数形成的yaml文件，双目IMU录包即刚才进行录包所生成的bag包，拷贝到了挂载目录下面。


挂载目录下准备好这四个文件后就可以开始准备进行双目IMU联合标定

运行下面命令进入kalibr docker内部，注意后面所跟路径/home/maxi/for_kalibr_docker需要和实际ubuntu下的路径相对应，不要简单复制命令。
```
sudo ./run_kalibr.sh /home/maxi/for_kalibr_docker
```
相机的yaml文件需要改为对应的刚才双目标定生成的对应yaml文件。

在docker内部终端参照下面格式运行命令
注意下面命令里的文件名要和实际我们给双目IMU联合标定准备的四个文件的文件名对应

```
kalibr_calibrate_imu_camera --target 标定板yaml文件 --cam 双目yaml文件 --imu imu的yaml文件 --bag 双目IMU录包
```
如
```
kalibr_calibrate_imu_camera --target apriltags.yaml --cam camchain-double_cam_20220223.yaml --imu imu.yaml --bag imu_stereo_20220223.bag
```
标定完会生成四个文件（图片仅供参考，非同一次标定生成文件）
![输入图片说明](picture/gitee/591ad1c6dcbb77d49461.png "屏幕截图.png")

在生成的pdf报告里面，两个相机的重投影误差都小于0.2才算可以。如下面两幅图所示。
![输入图片说明](picture/gitee/e5c095495f364701d0a0.png "屏幕截图.png")
![输入图片说明](picture/gitee/0b4a600c4507f61b621e.png "屏幕截图.png")

# 参数填写
填参数的时候，首先左右两个摄像头要对应好，不要乱了，哪个是cam0哪个是cam1。然后vins fusion的配置文件里面也是需要对应好
从下面这里可以看出 /camera/infra1/image_rect_raw 对应 /infra_left  ; /infra_left对应cam0 ; vins fusion的配置文件里面cam0对应 /camera/infra1/image_rect_raw ，cam0加载的是left.yaml，那么/camera/infra1/image_rect_raw也就是/infra_left标定出来的参数需要填写到left.yaml里面。
![输入图片说明](picture/gitee/165f79801e6cfc06aa8e.png "屏幕截图.png")
![输入图片说明](picture/gitee/fa12536cee858775c789.png "屏幕截图.png")
![输入图片说明](picture/gitee/c18a6191633e0bd1f5b5.png "屏幕截图.png")

所以left.yaml可以这么填写
![输入图片说明](picture/gitee/7e44d86d7fd2fa6ebaa5.png "屏幕截图.png")
right.yaml
![输入图片说明](picture/gitee/e49e4498ce86c2a74595.png "屏幕截图.png")

然后是对  realsense_stereo_imu_config.yaml  里面内容的一个替换，需要改动的是红框内的这几处。
![输入图片说明](picture/gitee/6c04e283ad5e4b5b1222.png "屏幕截图.png")

![输入图片说明](picture/gitee/2db37cada39eeffba5d7.png "屏幕截图.png")
时间偏差可取两者平均值
![输入图片说明](picture/gitee/e2159be5c2b3717d1836.png "屏幕截图.png")

IMU参数的填写需要注意，需要做一个连续时间到离散时间的转换，因为kalibr用的值是连续时间下的，而vins-fusion用的值是离散时间下的，所以在填入到vins-fusion配置文件之间，需要先做个转化，转换关系如下。其实就是对原先数值乘以一个imu话题的频率值的根号，比如imu话题频率是200hz，就乘以根号两百，也就约等于乘14.14。
![输入图片说明](picture/gitee/d5cd597c4ce4a95f75f6.png "屏幕截图.png")
![输入图片说明](picture/gitee/f91081f2eae4e438d80c.png "屏幕截图.png")


# 运行验证
走一段距离包括弯道再回到原点，看轨迹及坐标距离原点距离。
![输入图片说明](picture/gitee/f23a9d901e423a1ed277.png "屏幕截图.png")



# 获取D435i官方标定参数并写入到vins-fusion配置文件里（方法二）
在装有librealsense的ubuntu上插上D435i,并打开终端输入  rs-enumerate-devices -c

灰度摄像头0到IMU的外参，包括旋转矩阵和平移矩阵
![输入图片说明](picture/gitee/1e7ccba482b95b2c7df8.png "屏幕截图.png")
灰度摄像头1到IMU的外参，包括旋转矩阵和平移矩阵
![输入图片说明](picture/gitee/7e13777182082457c27c.png "屏幕截图.png")


![输入图片说明](picture/gitee/65254c9b66a828b55be4.png "屏幕截图.png")
![输入图片说明](picture/gitee/100d6b078127f4de5b8d.png "屏幕截图.png")
畸变参数的第五个数一般是0，可以不用管，只填前四个。
![输入图片说明](picture/gitee/c032ea3eb2a4dd183530.png "屏幕截图.png")

通过下面方式也可以看到两个灰度摄像头的内参及畸变参数
```
rostopic echo /camera/infra1/camera_info
rostopic echo /camera/infra2/camera_info
```