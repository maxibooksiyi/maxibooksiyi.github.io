通过MAVROS发送command_long类型mavlink消息方式介绍


COMMAND_LONG是一种常用的mavlink消息类型，用来给飞控发指令，比如QGC上点击解锁，本质是发送嵌套了MAV_CMD_COMPONENT_ARM_DISARM (400 )命令的COMMAND_LONG类型mavlink消息，QGC上左键点击选择Go to location指点飞行本质是发送嵌套了MAV_CMD_DO_REPOSITION（192）命令的COMMAND_LONG类型mavlink消息。

![输入图片说明](picture/gitee/ef9a271e26a2724db307.png "屏幕截图")
在Mavlink协议中，COMMAND_LONG类型和COMMAND_INT类型消息的区别主要在于参数的表示方式和精度。

    COMMAND_LONG消息：COMMAND_LONG类型消息使用32位浮点数参数（param1、param2、param3、param4）来传递参数值。这些参数可以是浮点数或整数，例如指定飞行速度、高度等。COMMAND_LONG消息使用全局坐标系（经度、纬度和相对或绝对高度）来指定目标位置。

    COMMAND_INT消息：COMMAND_INT类型消息使用32位整数参数（param1、param2、param3、param4）来传递参数值。这些参数通常被解释为整数型参数，例如指定航点序号、飞行模式等。COMMAND_INT消息使用整数解析度的全局坐标系来指定目标位置。

总的来说，COMMAND_LONG消息更适用于涉及浮点数类型参数（例如速度、距离等）和全局坐标系的操作指令，而COMMAND_INT消息则更适用于整数类型参数（例如航点序号、飞行模式等）和整数解析度的全局坐标系的操作指令。

COMMAND_LONG消息的结构定义如下，target_system和target_component分别对应目标系统和目标单元，可以理解为某系统中的某单元，用来标识无人机，confirmation可能是代表是否给命令发送方回复确认信息，表示接收到命令并执行成功（目前笔者未完全弄清楚，可以先赋值为0），command为具体嵌套的MAV_CMD的消息ID，param1~param7为具体嵌套的MAV_CMD消息的参数，其中不用的参数可以赋值为0。  
https://mavlink.io/zh/messages/common.html
![输入图片说明](picture/gitee/1f4f14fe18a9eede3a1a.png "屏幕截图")
MAV_CMD里ID是192的MAV_CMD_DO_REPOSITION消息的结构定义如下
https://mavlink.io/zh/messages/common.html#MAV_CMD_DO_REPOSITION
![输入图片说明](picture/gitee/721dcb9233e246068572.png "屏幕截图")

1 通过/mavros/cmd/command发送COMMAND_LONG消息

mavros中有对应的service可以实现COMMAND_LONG类型指令的发送，也就是/mavros/cmd/command这个service 
http://wiki.ros.org/mavros/Plugins
![输入图片说明](picture/gitee/274ec49c52d5173324ac.png "屏幕截图")
/mavros/cmd/command这个service对应的mavros_msgs/CommandLong.srv定义如下
http://docs.ros.org/en/api/mavros_msgs/html/srv/CommandLong.html
![输入图片说明](picture/gitee/0948131cf34141c30054.png "屏幕截图")

下面可以通过一个简单的python脚本，发送/mavros/cmd/command这个service，实现嵌套了ID是192的MAV_CMD的MAV_CMD_DO_REPOSITION消息的COMMAND_LONG消息的发送，从而实现无人机的指点飞行，飞到指定的经纬高位置上。  

新建一个cmd_long.py，并放入如下代码保存。  
其中关键的地方是param4 param5 param6 param7的赋值，分别对应期望的偏航，经度，纬度，高度，注意单位。  
```
#!/usr/bin/env python

import rospy
from mavros_msgs.srv import CommandLong

def send_reposition_command():
    rospy.wait_for_service('/mavros/cmd/command')
    try:
        send_command = rospy.ServiceProxy('/mavros/cmd/command', CommandLong)
        
        # 创建一个MAV_CMD_DO_REPOSITION指令
        command = CommandLong()
        command.broadcast = False  # 不广播
        command.command = 192  # MAV_CMD_DO_REPOSITION
        command.confirmation = 0  # 不需要确认
        command.param1 = 0  # speed
        command.param2 = 0  # 
        command.param3 = 0  # 
        command.param4 = 0  # yaw
        command.param5 = 47.398621  # 目标位置的纬度
        command.param6 = 8.547745  # 目标位置的经度
        command.param7 = 10  # 目标高度，单位：米
        
        # 发送指令
        response = send_command(command.broadcast, command.command, command.confirmation, command.param1, 
                                command.param2, command.param3, command.param4, command.param5, 
                                command.param6, command.param7)
        rospy.loginfo("Command sent: %s", response)
    except rospy.ServiceException as e:
        rospy.logerr("Service call failed: %s", e)

if __name__ == '__main__':
    rospy.init_node('send_reposition_command')
    send_reposition_command()

```
我们启动基础的px4 gazebo仿真之后，可以点击QGC上的take off使得无人机起飞悬停。
然后通过命令 python3 cmd_long.py 运行此python脚本，运行后，可以QGC查看mavlink消息，会发现运行脚本后比之前多了个 POSITION_TARGET_GLOBAL_INT 消息，可以看到里面的经纬高正是我们代码里设定的经纬高。  
![输入图片说明](picture/gitee/9d0a5e090002f2c044fc.png "屏幕截图")
无人机最终会飞到我们发送的期望经纬高的位置并保持悬停，实现和在QGC上左键点击选择Go to location一样的指点飞行效果。  
![输入图片说明](picture/gitee/dfbb0152ab27ffd82aa4.png "屏幕截图")

2 通过mavcmd命令发送COMMAND_LONG消息

除了通过代码，我们还可以以命令的方式基于mavros发送COMMAND_LONG指令，也就是下面介绍的mavcmd命令。
http://wiki.ros.org/mavros
![输入图片说明](picture/gitee/a3dfcaec56d64b2803ed.png "屏幕截图")

首先我们来通过mavcmd命令实现上面相同的指点飞行 

我们启动基础的px4 gazebo仿真之后，可以点击QGC上的take off使得无人机起飞悬停。然后打开一个终端运行下面命令，便可以实现和上面python脚本一样的指点飞行效果。
命令中，long代表发送的command_long类型指令，192指嵌套的具体的MAV_CMD消息ID，也就是对应的MAV_CMD_DO_REPOSITION这个消息，最后跟的7个数字也就是MAV_CMD_DO_REPOSITION消息里7项对应的值，和cmd_long.py里对这7项的赋值一样，最后四项对应的偏航，经度，纬度，高度，我们就赋值对应的偏航，经度，纬度，高度数值，注意单位，没有用到的参数可以赋值为0。
```
rosrun mavros mavcmd long 192 0 0 0 0 47.398621 8.547745 10
```
![输入图片说明](picture/gitee/340c17d79d140ed3dbe7.png "屏幕截图")
QGC查看mavlink消息，会发现运行命令后比之前多了个 POSITION_TARGET_GLOBAL_INT 消息，可以看到里面的经纬高正是我们命令里设定的经纬高
![输入图片说明](picture/gitee/689f76f0d12db694f46a.png "屏幕截图")
最终无人机飞到指定的经纬高的位置并悬停  
![输入图片说明](picture/gitee/591eb561bd180181d45f.png "屏幕截图")

实际中还常用到的一个mavcmd指令是用来修改IMU输出频率，使得MAVROS输出的IMU话题频率到200hz，用来跑基于飞控IMU的vins。 
启动px4.launch之后有时会遇到imu话题只有/mavros/imu/data发出来，而且话题频率只有15hz，/mavros/imu/data_raw话题没有发出来，可以通过下面命令使得/mavros/imu/data_raw话题发出来而且话题频率在200hz左右。这么做主要是给vins使用。但是/mavros/imu/data话题还是在15hz，这个不影响，vins是订阅/mavros/imu/data_raw话题。下面这个命令飞控重启后就会失效，需要重新运行。

具体命令如下，long代表发送command_long消息类型，511是具体嵌套的MAV_CMD的消息ID，也就是MAV_CMD_SET_MESSAGE_INTERVAL这个消息，后面跟的数字是这个MAV_CMD_SET_MESSAGE_INTERVAL消息里面的7个项的值，MAV_CMD_SET_MESSAGE_INTERVAL这个指令可以设置某个mavlink消息的间隔也就是频率，MAV_CMD_SET_MESSAGE_INTERVAL消息的第一项是要设置的mavlink消息的ID，这里设置的是HIGHRES_IMU，mavlink消息ID是105，所以511后面跟着的是105，MAV_CMD_SET_MESSAGE_INTERVAL消息第二项是消息间隔，单位微秒(这个在消息定义里面有写明)，1 秒=1000000 微秒(us)，我们要使得IMU数据输出频率是200hz，所以间隔是1000000 / 200 = 5000（us）,所以105后面跟着5000，其他没用到的项赋值为0即可。  
```
rosrun mavros mavcmd long 511 105 5000 0 0 0 0 0
```
MAV_CMD_SET_MESSAGE_INTERVAL（511）的定义如下
![输入图片说明](picture/gitee/83a33276de8e05e6adf2.png "屏幕截图")
HIGHRES_IMU（105）的定义如下  
![输入图片说明](picture/gitee/db5bed61f2eaf25452cc.png "屏幕截图")

