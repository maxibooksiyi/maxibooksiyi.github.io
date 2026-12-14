
首先需要确定好librealsense和realsense-ros的版本。

首先查看哪些librealense版本支持ubuntu20.04，比如这里2.50.0版本的librealsense显示是支持20.04的，那就可以选择2.50.0版本的librealsense。
https://github.com/IntelRealSense/librealsense/releases
![输入图片说明](picture/gitee/4c99f824354d20954f2e.png "屏幕截图")
确定好librealsense的版本之后，我们需要接着确定realsense-ros的版本，注意两者版本需要对应，librealsense和realsense-ros的版本对应可以通过如下方法确定，比如这里可以看到2.50.0版本的librealsense对应2.3.2的realsense-ros

https://github.com/IntelRealSense/realsense-ros/releases
![输入图片说明](picture/gitee/6096cf31f13f2f968d62.png "屏幕截图")
确定好librealsense和realsense-ros的版本之后，便可以开始依次源码编译安装librealsense和realsense-ros。

首先源码编译安装2.50.0版本的librealsense
```
git clone -b v2.50.0 https://github.com/IntelRealSense/librealsense
cd librealsense|mkdir build|cd build
cmake ..
make   (建议make -j8 不然可能编译将近一个小时)
sudo make install
```

再源码编译安装2.3.2版本的realsense-ros

```
mkdir realsense_ws|cd realsense_ws|mkdir src|cd src
git clone -b 2.3.2 https://github.com/IntelRealSense/realsense-ros.git
cd ..|cd ..
catkin_make
```
librealsense和realsense-ros的版本对应可以通过如下方法确定，比如这里可以看到2.50.0版本的librealsense对应2.3.2的realsense-ros
https://github.com/IntelRealSense/realsense-ros/releases  
![输入图片说明](picture/gitee/a47bc6b31a7c0858e609.png "屏幕截图")

这么编译完没有报错，但是通过rs_camera.launch起D430会有报错挂掉，如下图所示
![输入图片说明](picture/gitee/8eb5fc41cd423fee0909.png "屏幕截图")

需要按照这篇博文 https://blog.csdn.net/weixin_50578602/article/details/127648597 来解决这个报错。
 
![输入图片说明](picture/gitee/d2288bc4b8778e0d8934.png "屏幕截图")
![输入图片说明](picture/gitee/92719f28e2ff6538ff50.png "屏幕截图")
上面图片截图自博文 https://blog.csdn.net/weixin_50578602/article/details/127648597

这里总结下，也就是cmakelists里面加三处，都是opencv相关的，关键是确定好opencv的路径（方法是通过 sudo find / -iname "opencv" 找到opencv相关文件路径，最终找到OpenCVConfig.cmake的路径即可，set (OpenCV_DIR  "path") 中的path就填写OpenCVConfig.cmake所在文件夹的路径，这个路径不一定和上面博客中的相同，比如我的OrinNX上OpenCVConfig.cmake的路径通过命令查找后是如下图所示）
![输入图片说明](picture/gitee/6fa9b1629f69da6e1caf.png "屏幕截图")

具体对realsense2_camera功能包的cmakelists的三个地方，就是下面红框标出的三个地方，改完保存，再在工作空间catkin_make，再通过rs_camera.launch起D430就不会有报错挂掉了，可以正常发出深度图等话题。

![输入图片说明](picture/gitee/3d959cec3cd6aa77b5f7.png "屏幕截图")
![输入图片说明](picture/gitee/58e0943760f3e94d13e3.png "屏幕截图")

可以看到起realsense节点终端没有任何多余的警告，一般只要librealsense版本和realsense-ros版本对应，就会没有警告。

![输入图片说明](picture/gitee/846141ec6403b4765530.png "屏幕截图")
![输入图片说明](picture/gitee/0704f13e53a68b91a646.png "屏幕截图")

​
