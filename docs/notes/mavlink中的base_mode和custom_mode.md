mavlink中的base_mode和custom_mode(微信推文)

base_mode和custom_mode是mavlink心跳包中很重要的组成部分，用来反应无人机当前的模式状态。QGC地面站如何知道无人机当前是否解锁，处于什么模式，就是依靠心跳包里的base_mode和custom_mode，/mavros/state话题里的一些项的值，也是来自于心跳包里的base_mode和custom_mode。同时我们用QGC进行无人机的模式切换，QGC发送的是SET_MODE这个mavlink消息给飞控，里面也是靠base_mode和custom_mode。
![输入图片说明](picture/gitee/e6e881a7e76973eef2e2.png "屏幕截图")

custom_mode 用于表示自定义的飞行模式，比如px4和apm都有各自的一些定义的飞行模式，不完全相同，具体可以看http://wiki.ros.org/mavros/CustomModes 。现在也可以明白为什么px4把这些模式叫custom_mode了。所以真正看飞控处于什么飞行模式还是得看custom_mode的值。  
注意不是网上看到的一些说base_mode是当前模式，custom_mode是目标模式，不是的！！！
下图是PX4中的custom_mode
![输入图片说明](picture/gitee/aa54f60e7315db53e5ae.png "屏幕截图")

## base_mode

base_mode是一个uint8_t类型，里面又8个Bit位，每个bit位对应的含义如下，在MAV_MODE_FLAG里面有定义 
![输入图片说明](picture/gitee/cc559964a05111c18475.png "屏幕截图")
![输入图片说明](picture/gitee/cf4513a7300865ca35c1.png "屏幕截图")

![输入图片说明](picture/gitee/efb7bb9952f1c47a7547.png "屏幕截图")
在 MAVLink 中，base_mode 中的每一项的含义如下：

    MAV_MODE_FLAG_SAFETY_ARMED (0x80): 表示飞行器的安全模式已设为已解锁（armed）。这意味着电机已启用/运行/可以启动，准备好飞行。这个标志在发送命令 MAV_CMD_DO_SET_MODE 时应被忽略，而应改用 MAV_CMD_COMPONENT_ARM_DISARM。但是这个标志仍然可以用于报告解锁状态。

    MAV_MODE_FLAG_MANUAL_INPUT_ENABLED (0x40): 表示遥控器输入已启用。这意味着遥控器的信号可以影响飞行器的控制。

    MAV_MODE_FLAG_HIL_ENABLED (0x20): 表示硬件在环仿真模式已启用。在这种模式下，所有电机/执行器都被阻止，但内部软件完全可操作。这个模式通常用于地面仿真。

    MAV_MODE_FLAG_STABILIZE_ENABLED (0x10): 表示系统已启用姿态稳定模式。在这种模式下，系统通过电子方式稳定其姿态（有时也可能稳定位置），但需要进一步的控制输入来移动。

    MAV_MODE_FLAG_GUIDED_ENABLED (0x08): 表示引导模式已启用，系统飞行航点/任务项。在这种模式下，系统根据预设的航点或任务项进行飞行。

    MAV_MODE_FLAG_AUTO_ENABLED (0x04): 表示自主模式已启用，系统自行寻找目标位置。引导标志可以设置或不设置，这取决于实际的实现。

    MAV_MODE_FLAG_TEST_ENABLED (0x02): 表示系统已启用测试模式。这个标志用于临时系统测试，不应用于稳定的实现。

    MAV_MODE_FLAG_CUSTOM_MODE_ENABLED (0x01): 为将来使用而保留的自定义模式标志。

这些标志位可以组合使用以表示飞行器当前的操作模式和状态。例如，如果 base_mode 的值为 217（二进制表示为 11011001），表示飞行器已解锁、遥控器输入已启用、姿态稳定模式已启用、引导模式已启用，同时系统已进入测试模式。


所以在mavros的代码里看到base_mode这么被赋值，或者从base_mode里面获取一些比如是否解锁的信息，也就很好理解了。
```
  base_mode |= (uas->get_armed()) ? enum_value(MAV_MODE_FLAG::SAFETY_ARMED) : 0;
  base_mode |= (uas->get_hil_state()) ? enum_value(MAV_MODE_FLAG::HIL_ENABLED) : 0;
  base_mode |= enum_value(MAV_MODE_FLAG::CUSTOM_MODE_ENABLED);

```

![输入图片说明](picture/gitee/f25cc37b1f1bfe1d846c.png "屏幕截图")


## custom_mode
![输入图片说明](picture/gitee/efe60b9e7118265b0f78.png "屏幕截图")

mavros/mavros/src/lib/uas_stringify.cpp
```
//! PX4 custom mode -> string
static const cmode_map px4_cmode_map{{
  {px4::define_mode(px4::custom_mode::MAIN_MODE_MANUAL), "MANUAL"},
  {px4::define_mode(px4::custom_mode::MAIN_MODE_ACRO), "ACRO"},
  {px4::define_mode(px4::custom_mode::MAIN_MODE_ALTCTL), "ALTCTL"},
  {px4::define_mode(px4::custom_mode::MAIN_MODE_POSCTL), "POSCTL"},
  {px4::define_mode(px4::custom_mode::MAIN_MODE_OFFBOARD), "OFFBOARD"},
  {px4::define_mode(px4::custom_mode::MAIN_MODE_STABILIZED), "STABILIZED"},
  {px4::define_mode(px4::custom_mode::MAIN_MODE_RATTITUDE), "RATTITUDE"},
  {px4::define_mode_auto(px4::custom_mode::SUB_MODE_AUTO_MISSION), "AUTO.MISSION"},
  {px4::define_mode_auto(px4::custom_mode::SUB_MODE_AUTO_LOITER), "AUTO.LOITER"},
  {px4::define_mode_auto(px4::custom_mode::SUB_MODE_AUTO_RTL), "AUTO.RTL"},
  {px4::define_mode_auto(px4::custom_mode::SUB_MODE_AUTO_LAND), "AUTO.LAND"},
  {px4::define_mode_auto(px4::custom_mode::SUB_MODE_AUTO_RTGS), "AUTO.RTGS"},
  {px4::define_mode_auto(px4::custom_mode::SUB_MODE_AUTO_READY), "AUTO.READY"},
  {px4::define_mode_auto(px4::custom_mode::SUB_MODE_AUTO_TAKEOFF), "AUTO.TAKEOFF"},
  {px4::define_mode_auto(px4::custom_mode::SUB_MODE_AUTO_FOLLOW_TARGET), "AUTO.FOLLOW_TARGET"},
  {px4::define_mode_auto(px4::custom_mode::SUB_MODE_AUTO_PRECLAND), "AUTO.PRECLAND"},
}};
```

custom_mode是uint32_t类型，逻辑低16位保留，逻辑高16位分别由main_mode和sub_mode组成
https://gitee.com/maxibooksiyi/mavros/blob/master/mavros/include/mavros/px4_custom_mode.h
```
/**
 * @brief PX4 custom mode
 *
 * This union decodes uint32_t HEARTBEAT.custom_mode
 * and uint32_t SET_MODE.custom_mode.
 */
union custom_mode {
	enum MAIN_MODE : uint8_t {
		MAIN_MODE_MANUAL = 1,
		MAIN_MODE_ALTCTL,
		MAIN_MODE_POSCTL,
		MAIN_MODE_AUTO,
		MAIN_MODE_ACRO,
		MAIN_MODE_OFFBOARD,
		MAIN_MODE_STABILIZED,
		MAIN_MODE_RATTITUDE
	};

	enum SUB_MODE_AUTO : uint8_t {
		SUB_MODE_AUTO_READY = 1,
		SUB_MODE_AUTO_TAKEOFF,
		SUB_MODE_AUTO_LOITER,
		SUB_MODE_AUTO_MISSION,
		SUB_MODE_AUTO_RTL,
		SUB_MODE_AUTO_LAND,
		SUB_MODE_AUTO_RTGS,
		SUB_MODE_AUTO_FOLLOW_TARGET,
		SUB_MODE_AUTO_PRECLAND
	};

	struct {
		uint16_t reserved;
		uint8_t main_mode;
		uint8_t sub_mode;
	};

```
https://blog.csdn.net/nieji3057/article/details/127617132  
```
uint32 custom_mode = (main_mode<<16)|(sub_mode<<24);
```
其实你要看仿真px4发出的心跳包的custom_mode，没有那么麻烦,不用网口助手抓包，直接看QGC的mavlink inspector不就行了。  
![输入图片说明](picture/gitee/40a32687b57253edd720.png "屏幕截图")
这里也可以看出飞控发出的mavlink里面custom里 main_mode也是在最高字节啊。
![输入图片说明](picture/gitee/480ba954b7588a234f6f.png "屏幕截图")

现在也清楚了，QGC的这个mavlink inspector是显示接收到的mavlink，不是自己发出的mavlink。

实际给QGC发还是得sub_mode在最高字节，main_mode在次高字节。


PX4的一些模式的main_mode和sub_mode

   if(mode == "ACRO"){
      now_mode_id = 0;
      now_main_mode = 5;
      now_sub_mode = 0;
   }
   if(mode == "ALTCTL"){
      now_mode_id = 1;
      now_main_mode = 2;
      now_sub_mode = 0;
   }
   if(mode == "POSCTL"){
      now_mode_id = 2;
      now_main_mode = 3;
      now_sub_mode = 0;
   }
   if(mode == "OFFBOARD"){
      now_mode_id = 3;
      now_main_mode = 6;
      now_sub_mode = 0;
   }
   if(mode == "STABILIZED"){
      now_mode_id = 4;
      now_main_mode = 7;
      now_sub_mode = 0;
   }
   if(mode == "RATTITUDE"){
      now_mode_id = 5;
      now_main_mode = 8;
      now_sub_mode = 0;
   }
   if(mode == "AUTO.MISSION"){
      now_mode_id = 6;
      now_main_mode = 4;
      now_sub_mode = 4;
   }
   if(mode == "AUTO.LOITER"){
      now_mode_id = 7;
      now_main_mode = 4;
      now_sub_mode = 3;
   }
   if(mode == "AUTO.RTL"){
      now_mode_id = 8;
      now_main_mode = 4;
      now_sub_mode = 5;
   }
   if(mode == "AUTO.LAND"){
      now_mode_id = 9;
      now_main_mode = 4;
      now_sub_mode = 6;
   }
   if(mode == "AUTO.RTGS"){
      now_mode_id = 10;
      now_main_mode = 4;
      now_sub_mode = 7;
   }
   if(mode == "AUTO.READY"){
      now_mode_id = 11;
      now_main_mode = 4;
      now_sub_mode = 1;
   }
   if(mode == "AUTO.TAKEOFF"){
      now_mode_id = 12;
      now_main_mode = 4;
      now_sub_mode = 2;
   }



### 一个具体mavlink消息帧的解析，取出里面的base_mode和custom_mode
QGC切定高

```
FE 06 B0 FF BE 0B 00 00 02 00 01 1D B4 AF
```
切hold

```
FE 06 B0 FF BE 0B 00 00 04 03 01 1D E1 B1
```
切mission

```
FE 06 2E FF BE 0B 00 00 04 04 01 1D 43 4C
```
实际的存储顺序可以看对应消息的头文件，和mavlink协议里面列举顺序可能不同  
![输入图片说明](picture/gitee/915f177a9902b7648aeb.png "屏幕截图")
http://mavlink.io/zh/messages/common.html#
![输入图片说明](picture/gitee/369da6e51c4059262779.png "屏幕截图")

所以以切hold的消息帧为例，代表custom_mode的四个字节是00 00 04 03，而不是04 03 01 1D，这是需要注意的。  