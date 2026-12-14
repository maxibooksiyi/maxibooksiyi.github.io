# mavlink库详解，同时聊聊串口应用层协议解析

我曾经在写其他的无人机通信协议的解析时，参考了mavlink的解析函数，觉得它的解析函数的字节状态机解析方法挺好，能够很好处理串口通信里的粘包和分包的问题，当然很多其他的串口应用层协议解析也是用的字节状态机的方法，这里把mavlink的解析函数拿出来说说，对于写其他串口通信的解析函数很有参考意义。 

文章前面会先介绍下mavlink的基本知识，包括基本部署，mavlink库头文件结构分析，mavlink库的基本使用，接着详细介绍了最基础的mavlink消息心跳包，讲解了mavlink消息的打包发送和接收解析，再详细分析mavlink的解析函数，再进一步聊聊串口的应用层的协议解析方法，包括字节状态机型和缓冲区扫描型。文章篇幅略长，前半部分主要是介绍mavlink的基础知识，后半部分是讨论串口应用层协议的解析方法。       

同时说明一下，我们平常说串口解析时，实际指的是串口的应用层的协议解析，并不是指的单纯的UART协议解析，以mavlink为例 

    串口通信分层：物理层（电平/接口）-> 数据链路层 (协议层) (UART) -> 应用层 (MAVLink)。

再比如吊舱之类的通信协议啊，不管是基于串口的还是基于UDP的也都是应用层协议。  

## 1 mavlink协议介绍
MAVlink，顾名思义就是MAV+link，MAV = Micro Air Vehicle，也就是微型空中飞行器，MAVlink原意就是连上无人机，也就是和无人机进行通信，更准确地说是让地面站和无人机进行通信，当然现在还扩展到了让无人机和无人机之间以及无人机和机载无人机组件(比如吊舱)之间进行通信。  

 MAVLink 主要发行了两个版本: v1.0 和 v2.0 ，这两个版本向后兼容 （即 v2.0 版可以分析和发送 v1.0 版数据包)，还有mavlink库中mavlink v1的解析函数和mavlink v2的解析函数是共用一个的，mavlink v1和mavlink v2的帧格式依次如下面两张图所示：     
https://mavlink.io/en/guide/serialization.html  
![输入图片说明](picture/2026-03-23%2023-04-52%E5%B1%8F%E5%B9%95%E6%88%AA%E5%9B%BE.png)  
![输入图片说明](picture/2026-03-23%2023-13-02%E5%B1%8F%E5%B9%95%E6%88%AA%E5%9B%BE.png)

下面依次详细介绍下mavlink v1和mavlink v2的帧结构。   
### 1.1 MAVLink 1 帧结构

先看 MAVLink 1 的帧格式。

#### 1.1.1 MAVLink 1 帧布局

MAVLink 1 帧结构如下：

| 字段 | 长度（字节） | 说明 |
|---|---:|---|
| magic | 1 | 起始标志，固定为 `0xFE` |
| len | 1 | Payload 长度 |
| seq | 1 | 包序列号 |
| sysid | 1 | 系统 ID |
| compid | 1 | 组件 ID |
| msgid | 1 | 消息 ID |
| payload | N | 消息负载 |
| checksum | 2 | 校验和（X.25 CRC） |

因此，MAVLink 1 的固定头部长度为：

- **6 字节头部**
- **2 字节校验**
- 外加 **N 字节 payload**

总长度：

```text
1 + 1 + 1 + 1 + 1 + 1 + N + 2
= 8 + N 字节
```



#### 1.1.2 各字段详细解释

##### 1.1.2.1 magic（起始标志）

- 长度：1 字节
- 固定值：`0xFE`

作用：

- 标识一帧的开始



##### 1.1.2.2 len（payload 长度）

- 长度：1 字节
- 表示 payload 部分的字节数
- 取值范围：0~255

注意：

- `len` 只表示 **payload 的长度**
- **不包括** header 和 checksum

例如：

- 若 payload 长度为 9 字节，则 `len = 9`



##### 1.1.2.3 seq（序列号）

- 长度：1 字节
- 每发送一帧消息递增一次
- 0~255 循环

作用：

- 检测丢包
- 分析链路质量

例如：

- 上一包 `seq=100`
- 下一包应为 `101`
- 如果接收端收到 `103`，说明 `101` 和 `102` 中至少有包丢失



##### 1.1.2.4 sysid（系统 ID）

- 长度：1 字节
- 表示发送该消息的“系统”

典型系统：

- 飞控系统：system id = 1
- 地面站：system id = 255
- 伴飞计算机：也可分配独立 sysid

作用：

- 区分网络中的不同设备



##### 1.1.2.5 compid（组件 ID）

- 长度：1 字节
- 表示系统中的某个具体组件

例如一个无人机系统里可能有：

- 飞控主控
- IMU 模块
- 云台
- 相机
- 避障模块

这些都属于同一 `sysid` 下的不同 `compid`。

常见例子：

- `MAV_COMP_ID_AUTOPILOT1`
- `MAV_COMP_ID_CAMERA`
- `MAV_COMP_ID_GIMBAL`



##### 1.1.2.6 msgid（消息 ID）

- 长度：1 字节（MAVLink 1）
- 用于表明消息类型

例如：

- `HEARTBEAT`
- `ATTITUDE`
- `GPS_RAW_INT`
- `COMMAND_LONG`

每种消息类型在协议定义中都有固定 ID。

由于 MAVLink 1 的 msgid 只有 1 字节，所以最多只能表示：

```text
0 ~ 255
```

这也是 MAVLink 2 改进的重要原因之一。



##### 1.1.2.7 payload（消息负载）

- 长度：N 字节，由 `len` 指定
- 存放具体业务数据

例如 `HEARTBEAT` 消息中，payload 会包含：

- 飞行模式
- 自动驾驶仪类型
- 系统类型
- 系统状态
- MAVLink 版本等

payload 的结构由对应消息定义文件（XML）决定。



##### 1.1.2.8 checksum（校验和）

- 长度：2 字节
- 使用 **X.25 CRC**
- 小端序发送

作用：

- 检查消息是否在传输过程中损坏

MAVLink 的 CRC 不仅对帧头部分字段和 payload 计算，还会额外加入一个称为 **CRC_EXTRA** 的字节，用于增强消息类型校验能力。

这意味着：

- 即使 payload 字节数对了
- 但如果消息定义不一致
- 也可能 CRC 校验失败

这是 MAVLink 非常重要的设计。



### 1.2 MAVLink 2 帧结构

MAVLink 2 是对 v1 的增强版。

#### 1.2.1 MAVLink 2 帧布局

MAVLink 2 的帧格式如下：

| 字段 | 长度（字节） | 说明 |
|---|---:|---|
| magic | 1 | 起始标志，固定为 `0xFD` |
| len | 1 | Payload 长度 |
| incompat_flags | 1 | 不兼容标志 |
| compat_flags | 1 | 兼容标志 |
| seq | 1 | 包序列号 |
| sysid | 1 | 系统 ID |
| compid | 1 | 组件 ID |
| msgid | 3 | 24 位消息 ID |
| payload | N | 消息负载 |
| checksum | 2 | X.25 CRC |
| signature | 13 | 可选签名 |

固定头长度变成：

- **10 字节头部**
- **2 字节校验**
- 可选 **13 字节签名**

总长度：

```text
10 + N + 2            （无签名）
10 + N + 2 + 13       （有签名）
```



#### 1.2.2 MAVLink 2 字段详解

##### 1.2.2.1 magic

- 固定值：`0xFD`

用于表明这是 **MAVLink 2** 帧，而不是 MAVLink 1。

- MAVLink 1: `0xFE`
- MAVLink 2: `0xFD`

接收端看到起始字节后，就知道后续头部该怎么解析。



##### 1.2.2.2 len

和 v1 一样，表示 payload 长度。



##### 1.2.2.3 incompat_flags（不兼容标志）

- 长度：1 字节

对于携带签名的数据包，其 incompatibility flags 字段的 0x01 位会被置为 1



##### 1.2.2.4 compat_flags（兼容标志）

- 长度：1 字节

如果某位被置位，即使接收端不理解，也**仍然可以继续处理消息**。

这类标志表示“向后兼容”的扩展。



##### 1.2.2.5 seq / sysid / compid

这三个字段含义与 MAVLink 1 完全一致：

- `seq`：序列号
- `sysid`：系统 ID
- `compid`：组件 ID



##### 1.2.2.6 msgid（3 字节）

这是 MAVLink 2 的重要升级点。

- 长度：3 字节
- 24 位消息 ID
- 可表示更大的消息编号空间

消息 ID 范围理论上可达：

```text
0 ~ 16777215
```

当然，实际协议定义不会用满这个范围，但它为扩展提供了极大空间。

注意：

- 这 3 个字节按**低字节在前**传输（小端风格）
- 例如消息 ID = `33`，则可表示为：
  - `0x21 0x00 0x00`



##### 1.2.2.7 payload

和 v1 一样，存储业务数据。

但 MAVLink 2 在 payload 上做了两个重要增强：

1）支持扩展字段
消息定义可以包含 extension fields，用于向后兼容扩展。

2）支持尾部零截断（truncation）
如果 payload 尾部的扩展字段全为 0，则发送时可以省略这些尾部 0 字节，以减少带宽。

也就是说：

- 消息定义长度可能是固定的
- 但实际发送时 `len` 可能更短

这也是 MAVLink 2 比 MAVLink 1 更节省链路资源的原因之一。



##### 1.2.2.8 checksum

仍然是 2 字节 X.25 CRC。

计算时会覆盖：

- 从 `len` 开始到 payload 结束的内容
- 再附加一个 **CRC_EXTRA**

**注意：起始字节 `magic` 不参与 CRC。**



##### 1.2.2.9 signature（可选签名）

- 长度：13 字节
- 仅在启用签名时存在

签名字段主要用于防止消息伪造和重放攻击，适合安全性要求较高的链路。

签名部分通常包括：

| 子字段 | 长度 | 说明 |
|---|---:|---|
| link_id | 1 | 链路 ID |
| timestamp | 6 | 时间戳 |
| signature | 6 | 签名值截断部分 |

作用：

- 验证消息来源
- 增强链路安全性
- 防止简单注入

注意：

- 不是所有系统都启用签名
- 启用签名后，接收端必须持有共享密钥才能验证



###  1.3 MAVLink 1 与 MAVLink 2 帧结构对比

| 项目 | MAVLink 1 | MAVLink 2 |
|---|---|---|
| 起始字节 | `0xFE` | `0xFD` |
| 头部长度 | 6 字节 | 10 字节 |
| msgid 长度 | 1 字节 | 3 字节 |
| 签名支持 | 不支持 | 支持 |
| 扩展字段 | 不支持 | 支持 |
| 尾部零截断 | 不支持 | 支持 |
| 兼容/不兼容标志 | 无 | 有 |
| 扩展能力 | 较弱 | 很强 |

总结：

- **MAVLink 1 更简单**
- **MAVLink 2 更现代、可扩展、安全性更好**



## 2 mavlink库部署分析与使用 
### 2.1 mavlink库在ubuntu上的部署  

参考 https://mavlink.io/zh/getting_started/generate_libraries.html  
这里以Ubuntu下用命令行的方式部署为例   

```
sudo apt install python3-pip

git clone https://github.com/mavlink/mavlink.git --recursive
cd mavlink

python3 -m pip install -r pymavlink/requirements.txt

python3 -m pymavlink.tools.mavgen --lang=C --wire-protocol=2.0 --output=./include/ message_definitions/v1.0/common.xml

```

注意不要直接git clone https://github.com/mavlink/mavlink，那样/mavlink/pymavlink/文件夹下会是空的，pymavlink子仓库没有clone下来。  


运行python3 -m pip install -r pymavlink/requirements.txt后的终端打印   
```
maxi@maxi:~/mavlink$ python3 -m pip install -r pymavlink/requirements.txt
Collecting fastcrc (from -r pymavlink/requirements.txt (line 1))
  Downloading https://files.pythonhosted.org/packages/b8/3a/60293f7eae505634bcec5d47fc2416fa88a64c5dbaa403ea475198f2a3b3/fastcrc-0.2.1-cp36-abi3-manylinux_2_5_x86_64.manylinux1_x86_64.whl (1.0MB)
    100% |████████████████████████████████| 1.0MB 867kB/s 
Collecting lxml>=3.6.0 (from -r pymavlink/requirements.txt (line 2))
  Downloading https://files.pythonhosted.org/packages/ff/78/1d8a946398eb47680d1996118facc05c4404ba185365deef22f0f0d68f6d/lxml-5.4.0-cp36-cp36m-manylinux_2_5_x86_64.manylinux1_x86_64.whl (5.0MB)
    100% |████████████████████████████████| 5.0MB 314kB/s 
Collecting setuptools>=42 (from -r pymavlink/requirements.txt (line 3))
  Downloading https://files.pythonhosted.org/packages/b0/3a/88b210db68e56854d0bcf4b38e165e03be377e13907746f825790f3df5bf/setuptools-59.6.0-py3-none-any.whl (952kB)
    100% |████████████████████████████████| 962kB 1.7MB/s 
Collecting wheel>=0.37.1 (from -r pymavlink/requirements.txt (line 4))
  Using cached https://files.pythonhosted.org/packages/27/d6/003e593296a85fd6ed616ed962795b2f87709c3eee2bca4f6d0fe55c6d00/wheel-0.37.1-py2.py3-none-any.whl
Collecting pytest<=7.4.4 (from -r pymavlink/requirements.txt (line 7))
  Using cached https://files.pythonhosted.org/packages/38/93/c7c0bd1e932b287fb948eb9ce5a3d6307c9fc619db1e199f8c8bc5dad95f/pytest-7.0.1-py3-none-any.whl
Collecting syrupy (from -r pymavlink/requirements.txt (line 8))
  Using cached https://files.pythonhosted.org/packages/ec/86/b4741f2278c7ae937e496879a3b6443579a462efe10134997dc44e026ec1/syrupy-2.3.1-py3-none-any.whl
Collecting wsproto (from -r pymavlink/requirements.txt (line 9))
  Downloading https://files.pythonhosted.org/packages/ea/25/0934b1d00f404d75335b144d4396e01998f25db8953bf54b4d6fe65b80ab/wsproto-1.0.0-py3-none-any.whl
Collecting iniconfig (from pytest<=7.4.4->-r pymavlink/requirements.txt (line 7))
  Using cached https://files.pythonhosted.org/packages/9b/dd/b3c12c6d707058fa947864b67f0c4e0c39ef8610988d7baea9578f3c48f3/iniconfig-1.1.1-py2.py3-none-any.whl
Collecting pluggy<2.0,>=0.12 (from pytest<=7.4.4->-r pymavlink/requirements.txt (line 7))
  Using cached https://files.pythonhosted.org/packages/9e/01/f38e2ff29715251cf25532b9082a1589ab7e4f571ced434f98d0139336dc/pluggy-1.0.0-py2.py3-none-any.whl
Collecting packaging (from pytest<=7.4.4->-r pymavlink/requirements.txt (line 7))
  Using cached https://files.pythonhosted.org/packages/05/8e/8de486cbd03baba4deef4142bd643a3e7bbe954a784dc1bb17142572d127/packaging-21.3-py3-none-any.whl
Collecting importlib-metadata>=0.12; python_version < "3.8" (from pytest<=7.4.4->-r pymavlink/requirements.txt (line 7))
  Using cached https://files.pythonhosted.org/packages/a0/a1/b153a0a4caf7a7e3f15c2cd56c7702e2cf3d89b1b359d1f1c5e59d68f4ce/importlib_metadata-4.8.3-py3-none-any.whl
Collecting py>=1.8.2 (from pytest<=7.4.4->-r pymavlink/requirements.txt (line 7))
  Using cached https://files.pythonhosted.org/packages/f6/f0/10642828a8dfb741e5f3fbaac830550a518a775c7fff6f04a007259b0548/py-1.11.0-py2.py3-none-any.whl
Collecting tomli>=1.0.0 (from pytest<=7.4.4->-r pymavlink/requirements.txt (line 7))
  Using cached https://files.pythonhosted.org/packages/05/e4/74f9440db36734d7ba83c574c1e7024009ce849208a41f90e94a134dc6d1/tomli-1.2.3-py3-none-any.whl
Collecting attrs>=19.2.0 (from pytest<=7.4.4->-r pymavlink/requirements.txt (line 7))
  Using cached https://files.pythonhosted.org/packages/fb/6e/6f83bf616d2becdf333a1640f1d463fef3150e2e926b7010cb0f81c95e88/attrs-22.2.0-py3-none-any.whl
Collecting colored<2.0.0,>=1.3.92 (from syrupy->-r pymavlink/requirements.txt (line 8))
Collecting dataclasses<0.9.0,>=0.8.0; python_version >= "3.6" and python_version < "3.7" (from syrupy->-r pymavlink/requirements.txt (line 8))
  Using cached https://files.pythonhosted.org/packages/fe/ca/75fac5856ab5cfa51bbbcefa250182e50441074fdc3f803f6e76451fab43/dataclasses-0.8-py3-none-any.whl
Collecting h11<1,>=0.9.0 (from wsproto->-r pymavlink/requirements.txt (line 9))
  Downloading https://files.pythonhosted.org/packages/19/d2/32a15a4955be1b8114a1c570999eefd31279c7f9aa2d2a43d492a79b53c5/h11-0.13.0-py3-none-any.whl (58kB)
    100% |████████████████████████████████| 61kB 1.5MB/s 
Collecting pyparsing!=3.0.5,>=2.0.2 (from packaging->pytest<=7.4.4->-r pymavlink/requirements.txt (line 7))
  Downloading https://files.pythonhosted.org/packages/e5/0c/0e3c05b1c87bb6a1c76d281b0f35e78d2d80ac91b5f8f524cebf77f51049/pyparsing-3.1.4-py3-none-any.whl (104kB)
    100% |████████████████████████████████| 112kB 4.0MB/s 
Collecting zipp>=0.5 (from importlib-metadata>=0.12; python_version < "3.8"->pytest<=7.4.4->-r pymavlink/requirements.txt (line 7))
  Using cached https://files.pythonhosted.org/packages/bd/df/d4a4974a3e3957fd1c1fa3082366d7fff6e428ddb55f074bf64876f8e8ad/zipp-3.6.0-py3-none-any.whl
Collecting typing-extensions>=3.6.4; python_version < "3.8" (from importlib-metadata>=0.12; python_version < "3.8"->pytest<=7.4.4->-r pymavlink/requirements.txt (line 7))
  Using cached https://files.pythonhosted.org/packages/45/6b/44f7f8f1e110027cf88956b59f2fad776cca7e1704396d043f89effd3a0e/typing_extensions-4.1.1-py3-none-any.whl
Installing collected packages: fastcrc, lxml, setuptools, wheel, iniconfig, zipp, typing-extensions, importlib-metadata, pluggy, pyparsing, packaging, py, tomli, attrs, pytest, colored, dataclasses, syrupy, h11, wsproto
Successfully installed attrs-22.2.0 colored-1.4.4 dataclasses-0.8 fastcrc-0.2.1 h11-0.13.0 importlib-metadata-4.8.3 iniconfig-1.1.1 lxml-5.4.0 packaging-21.3 pluggy-1.0.0 py-1.11.0 pyparsing-3.1.4 pytest-7.0.1 setuptools-59.6.0 syrupy-2.3.1 tomli-1.2.3 typing-extensions-4.1.1 wheel-0.37.1 wsproto-1.0.0 zipp-3.6.0
maxi@maxi:~/mavlink$ 
```

运行python3 -m pymavlink.tools.mavgen --lang=C --wire-protocol=2.0 --output=./include/ message_definitions/v1.0/common.xml 后的终端打印  
```
maxi@maxi:~/mavlink$ python3 -m pymavlink.tools.mavgen --lang=C --wire-protocol=2.0 --output=./include/ message_definitions/v1.0/common.xml
Validating message_definitions/v1.0/common.xml
Parsing message_definitions/v1.0/common.xml
CAMERA_TRACKING_STATUS_FLAGS_IDLE has invalid values (bitmask must have powers of 2)
Validating /home/maxi/mavlink/message_definitions/v1.0/standard.xml
Parsing /home/maxi/mavlink/message_definitions/v1.0/standard.xml
MAV_BOOL_FALSE has invalid values (bitmask must have powers of 2)
Validating /home/maxi/mavlink/message_definitions/v1.0/minimal.xml
Parsing /home/maxi/mavlink/message_definitions/v1.0/minimal.xml
Found 234 MAVLink message types in 3 XML files
Generating C implementation in directory ./include/common
Generating C implementation in directory ./include/standard
Generating C implementation in directory ./include/minimal
Copying fixed headers for protocol 2.0 to ./include/
maxi@maxi:~/mavlink$ 

```



对python3 -m pymavlink.tools.mavgen --lang=C --wire-protocol=2.0 --output=./include/ message_definitions/v1.0/common.xml命令的解释，此命令是在mavlink文件夹下的终端运行的     
    作用：运行 MAVLink 代码生成器 mavgen，根据指定的 XML 消息定义文件生成 C 语言的 MAVLink 库代码。

    参数解释：

        --lang=C：指定输出语言为 C（也可选 C++、Python 等）。

        --wire-protocol=2.0：指定使用 MAVLink 2.0 协议（比 1.0 更现代，支持消息扩展和签名）。

        --output=./include/：将生成的代码输出到当前目录下的 include 文件夹（若不存在会自动创建）。

        message_definitions/v1.0/common.xml：消息定义文件路径，这里使用的是 MAVLink 官方定义的标准通用消息集（common.xml）。

    结果：在 ./include/ 目录下生成一系列 .h 头文件（如 mavlink.h），这些头文件包含了 MAVLink 消息的序列化/反序列化函数、消息结构体等，可供 C 语言项目直接包含使用。

我们所讲的mavlink库就是这个include文件夹部分，实际真正参与代码编译运行的就是这些头文件，mavlink官方给的预先基于所有XML文件生成好的c的mavlink库(C MAVLink Source Files (only) are auto-generated for the latest versions of all message specifications/dialects)也是如此https://github.com/mavlink/c_library_v2 ，只是它包含了所有xml文件生成的头文件，而我们则是就用最通用的common.xml生成的头文件，这样mavlink库更为小巧，但也够用了。        

注意，命令里的 v1.0 只是一个 XML 消息定义文件的版本标签，不是指的mavlink 1.0，mavlink/message_definitions文件夹下只有v1.0这么一个文件夹，如下图所示，message_definitions/v1.0/就当作一个普通路径即可，生成的 C 代码将遵循 MAVLink 1.0 还是 2.0 协议的，是 --wire-protocol 参数，--wire-protocol=2.0 指示 mavgen 工具按照 MAVLink 2.0 协议的规则来生成 C 代码。  
![输入图片说明](picture/2026-04-05%2009-07-46%E5%B1%8F%E5%B9%95%E6%88%AA%E5%9B%BE.png)


#### 2.1.1 为什么要通过XML文件生成mavlink库  
像 MAVLink 这种 “通过统一的描述文件（如 XML）定义协议，然后使用脚本自动生成目标语言（C/C++、Python、Java 等）代码文件” 的架构设计模式，在软件工程中被称为 基于 IDL（Interface Definition Language，接口描述语言）的代码生成机制。   
MAVLink 使用 XML 生成代码的本质是为了 “数据定义与传输代码解耦” 和 “多语言/跨平台一致性” 。只要你看到了需要跨多种硬件、多种编程语言且追求高性能扩展的通信协议，几乎都会采用这种“描述文件 + 自动生成”的架构。 
还有我们熟悉的ROS里面，ROS消息的头文件就是通过.msg文件生成的。   

MAVLink 官方项目提供代码生成工具，可以从 XML 自动生成多种语言的通信库，例如：

    C / C++
    Python
    JavaScript
    Java
    C#
    Rust 等

这使得 MAVLink 能同时应用于：

    飞控固件
    地面站软件
    仿真系统
    板载计算机
    相机、云台等设备

使得mavlink形成了完整工具链和跨平台生态。     

而且我们去看mavlink的各个消息的头文件，里面的结构是一致的，如下面所示，里面都是消息对应的结构体以及一些针对此消息的打包解析函数的定义，要真的一个头文件这么一个个去手写，确实是非常费劲的事情，由XML自动生成这些头文件确实就免去了很多重复性的工作。
```
mavlink_msg_xxx.h
│
├── 宏定义（MSG ID、长度、CRC_EXTRA 等）
├── typedef struct mavlink_xxx_t { ... }   ← Payload 结构体
│
├── mavlink_msg_xxx_pack()                 ← 打包
├── mavlink_msg_xxx_pack_chan()            ← 打包（指定通道）
├── mavlink_msg_xxx_encode()              ← 编码（Payload结构体输入）
├── mavlink_msg_xxx_encode_chan()         ← 编码（Payload结构体 + 通道）
│
├── mavlink_msg_xxx_send()               ← 发送（封装打包 + 发送的完整流程，需UART 支持）
├── mavlink_msg_xxx_send_buf()           ← 发送（外部 buffer）
│
├── mavlink_msg_xxx_get_field_yyy()      ← 直接获取mavlink_message_t消息payload中某个具体字段的值（多个这样的函数）
└── mavlink_msg_xxx_decode()             ← mavlink_message_t结构体解码到Payload结构体
```

### 2.2 mavlink库分析  
基于common.xml生成头文件后的include目录下的文件结构如下所示  

```
./mavlink/include/
├── checksum.h
├── mavlink_conversions.h
├── mavlink_get_info.h
├── mavlink_helpers.h
├── mavlink_sha256.h
├── mavlink_types.h
├── protocol.h
├── minimal/
│   ├── mavlink.h
│   ├── mavlink_msg_heartbeat.h
│   ├── minimal.h
│   ├── testsuite.h
│   └── version.h
├── standard/
│   ├── mavlink.h
│   ├── mavlink_msg_autopilot_version.h
│   ├── mavlink_msg_global_position_int.h
│   ├── standard.h
│   ├── testsuite.h
│   └── version.h
└── common/
    ├── common.h
    ├── mavlink.h
    ├── mavlink_msg_actuator_control_target.h
    ├── mavlink_msg_actuator_output_status.h
    ├── mavlink_msg_adsb_vehicle.h
    ├── mavlink_msg_airspeed.h
    ├── mavlink_msg_ais_vessel.h
    ├── mavlink_msg_altitude.h
    ├── mavlink_msg_attitude.h
    ├── mavlink_msg_attitude_quaternion_cov.h
    ├── mavlink_msg_attitude_quaternion.h
    ├── mavlink_msg_attitude_target.h
    ├── mavlink_msg_att_pos_mocap.h
    ├── mavlink_msg_auth_key.h
    ├── mavlink_msg_autopilot_state_for_gimbal_device.h
    ├── mavlink_msg_available_modes.h
    ├── mavlink_msg_available_modes_monitor.h
    ├── mavlink_msg_battery_info.h
    ├── mavlink_msg_battery_status.h
    ├── mavlink_msg_button_change.h
    ├── mavlink_msg_camera_capture_status.h
    ├── mavlink_msg_camera_fov_status.h
    ├── mavlink_msg_camera_image_captured.h
    ├── mavlink_msg_camera_information.h
    ├── mavlink_msg_camera_settings.h
    ├── mavlink_msg_camera_thermal_range.h
    ├── mavlink_msg_camera_tracking_geo_status.h
    ├── mavlink_msg_camera_tracking_image_status.h
    ├── mavlink_msg_camera_trigger.h
    ├── mavlink_msg_canfd_frame.h
    ├── mavlink_msg_can_filter_modify.h
    ├── mavlink_msg_can_frame.h
    ├── mavlink_msg_cellular_config.h
    ├── mavlink_msg_cellular_status.h
    ├── mavlink_msg_change_operator_control_ack.h
    ├── mavlink_msg_change_operator_control.h
    ├── mavlink_msg_collision.h
    ├── mavlink_msg_command_ack.h
    ├── mavlink_msg_command_cancel.h
    ├── mavlink_msg_command_int.h
    ├── mavlink_msg_command_long.h
    ├── mavlink_msg_component_information_basic.h
    ├── mavlink_msg_component_information.h
    ├── mavlink_msg_component_metadata.h
    ├── mavlink_msg_control_system_state.h
    ├── mavlink_msg_current_event_sequence.h
    ├── mavlink_msg_current_mode.h
    ├── mavlink_msg_data_stream.h
    ├── mavlink_msg_data_transmission_handshake.h
    ├── mavlink_msg_debug_float_array.h
    ├── mavlink_msg_debug.h
    ├── mavlink_msg_debug_vect.h
    ├── mavlink_msg_distance_sensor.h
    ├── mavlink_msg_efi_status.h
    ├── mavlink_msg_encapsulated_data.h
    ├── mavlink_msg_esc_info.h
    ├── mavlink_msg_esc_status.h
    ├── mavlink_msg_estimator_status.h
    ├── mavlink_msg_event.h
    ├── mavlink_msg_extended_sys_state.h
    ├── mavlink_msg_fence_status.h
    ├── mavlink_msg_figure_eight_execution_status.h
    ├── mavlink_msg_file_transfer_protocol.h
    ├── mavlink_msg_flight_information.h
    ├── mavlink_msg_follow_target.h
    ├── mavlink_msg_fuel_status.h
    ├── mavlink_msg_generator_status.h
    ├── mavlink_msg_gimbal_device_attitude_status.h
    ├── mavlink_msg_gimbal_device_information.h
    ├── mavlink_msg_gimbal_device_set_attitude.h
    ├── mavlink_msg_gimbal_manager_information.h
    ├── mavlink_msg_gimbal_manager_set_attitude.h
    ├── mavlink_msg_gimbal_manager_set_manual_control.h
    ├── mavlink_msg_gimbal_manager_set_pitchyaw.h
    ├── mavlink_msg_gimbal_manager_status.h
    ├── mavlink_msg_global_position_int_cov.h
    ├── mavlink_msg_global_position_sensor.h
    ├── mavlink_msg_global_vision_position_estimate.h
    ├── mavlink_msg_gps2_raw.h
    ├── mavlink_msg_gps2_rtk.h
    ├── mavlink_msg_gps_global_origin.h
    ├── mavlink_msg_gps_inject_data.h
    ├── mavlink_msg_gps_input.h
    ├── mavlink_msg_gps_raw_int.h
    ├── mavlink_msg_gps_rtcm_data.h
    ├── mavlink_msg_gps_rtk.h
    ├── mavlink_msg_gps_status.h
    ├── mavlink_msg_high_latency2.h
    ├── mavlink_msg_high_latency.h
    ├── mavlink_msg_highres_imu.h
    ├── mavlink_msg_hil_actuator_controls.h
    ├── mavlink_msg_hil_controls.h
    ├── mavlink_msg_hil_gps.h
    ├── mavlink_msg_hil_optical_flow.h
    ├── mavlink_msg_hil_rc_inputs_raw.h
    ├── mavlink_msg_hil_sensor.h
    ├── mavlink_msg_hil_state.h
    ├── mavlink_msg_hil_state_quaternion.h
    ├── mavlink_msg_home_position.h
    ├── mavlink_msg_hygrometer_sensor.h
    ├── mavlink_msg_illuminator_status.h
    ├── mavlink_msg_isbd_link_status.h
    ├── mavlink_msg_landing_target.h
    ├── mavlink_msg_link_node_status.h
    ├── mavlink_msg_local_position_ned_cov.h
    ├── mavlink_msg_local_position_ned.h
    ├── mavlink_msg_local_position_ned_system_global_offset.h
    ├── mavlink_msg_log_data.h
    ├── mavlink_msg_log_entry.h
    ├── mavlink_msg_log_erase.h
    ├── mavlink_msg_logging_ack.h
    ├── mavlink_msg_logging_data_acked.h
    ├── mavlink_msg_logging_data.h
    ├── mavlink_msg_log_request_data.h
    ├── mavlink_msg_log_request_end.h
    ├── mavlink_msg_log_request_list.h
    ├── mavlink_msg_mag_cal_report.h
    ├── mavlink_msg_manual_control.h
    ├── mavlink_msg_manual_setpoint.h
    ├── mavlink_msg_memory_vect.h
    ├── mavlink_msg_message_interval.h
    ├── mavlink_msg_mission_ack.h
    ├── mavlink_msg_mission_clear_all.h
    ├── mavlink_msg_mission_count.h
    ├── mavlink_msg_mission_current.h
    ├── mavlink_msg_mission_item.h
    ├── mavlink_msg_mission_item_int.h
    ├── mavlink_msg_mission_item_reached.h
    ├── mavlink_msg_mission_request.h
    ├── mavlink_msg_mission_request_int.h
    ├── mavlink_msg_mission_request_list.h
    ├── mavlink_msg_mission_request_partial_list.h
    ├── mavlink_msg_mission_set_current.h
    ├── mavlink_msg_mission_write_partial_list.h
    ├── mavlink_msg_mount_orientation.h
    ├── mavlink_msg_named_value_float.h
    ├── mavlink_msg_named_value_int.h
    ├── mavlink_msg_nav_controller_output.h
    ├── mavlink_msg_obstacle_distance.h
    ├── mavlink_msg_odometry.h
    ├── mavlink_msg_onboard_computer_status.h
    ├── mavlink_msg_open_drone_id_arm_status.h
    ├── mavlink_msg_open_drone_id_authentication.h
    ├── mavlink_msg_open_drone_id_basic_id.h
    ├── mavlink_msg_open_drone_id_location.h
    ├── mavlink_msg_open_drone_id_message_pack.h
    ├── mavlink_msg_open_drone_id_operator_id.h
    ├── mavlink_msg_open_drone_id_self_id.h
    ├── mavlink_msg_open_drone_id_system.h
    ├── mavlink_msg_open_drone_id_system_update.h
    ├── mavlink_msg_optical_flow.h
    ├── mavlink_msg_optical_flow_rad.h
    ├── mavlink_msg_orbit_execution_status.h
    ├── mavlink_msg_param_error.h
    ├── mavlink_msg_param_ext_ack.h
    ├── mavlink_msg_param_ext_request_list.h
    ├── mavlink_msg_param_ext_request_read.h
    ├── mavlink_msg_param_ext_set.h
    ├── mavlink_msg_param_ext_value.h
    ├── mavlink_msg_param_map_rc.h
    ├── mavlink_msg_param_request_list.h
    ├── mavlink_msg_param_request_read.h
    ├── mavlink_msg_param_set.h
    ├── mavlink_msg_param_value.h
    ├── mavlink_msg_ping.h
    ├── mavlink_msg_play_tune.h
    ├── mavlink_msg_play_tune_v2.h
    ├── mavlink_msg_position_target_global_int.h
    ├── mavlink_msg_position_target_local_ned.h
    ├── mavlink_msg_power_status.h
    ├── mavlink_msg_protocol_version.h
    ├── mavlink_msg_radio_status.h
    ├── mavlink_msg_raw_imu.h
    ├── mavlink_msg_raw_pressure.h
    ├── mavlink_msg_raw_rpm.h
    ├── mavlink_msg_rc_channels.h
    ├── mavlink_msg_rc_channels_override.h
    ├── mavlink_msg_rc_channels_raw.h
    ├── mavlink_msg_rc_channels_scaled.h
    ├── mavlink_msg_relay_status.h
    ├── mavlink_msg_request_data_stream.h
    ├── mavlink_msg_request_event.h
    ├── mavlink_msg_resource_request.h
    ├── mavlink_msg_response_event_error.h
    ├── mavlink_msg_safety_allowed_area.h
    ├── mavlink_msg_safety_set_allowed_area.h
    ├── mavlink_msg_scaled_imu2.h
    ├── mavlink_msg_scaled_imu3.h
    ├── mavlink_msg_scaled_imu.h
    ├── mavlink_msg_scaled_pressure2.h
    ├── mavlink_msg_scaled_pressure3.h
    ├── mavlink_msg_scaled_pressure.h
    ├── mavlink_msg_serial_control.h
    ├── mavlink_msg_servo_output_raw.h
    ├── mavlink_msg_set_actuator_control_target.h
    ├── mavlink_msg_set_attitude_target.h
    ├── mavlink_msg_set_gps_global_origin.h
    ├── mavlink_msg_set_home_position.h
    ├── mavlink_msg_set_mode.h
    ├── mavlink_msg_set_position_target_global_int.h
    ├── mavlink_msg_set_position_target_local_ned.h
    ├── mavlink_msg_setup_signing.h
    ├── mavlink_msg_sim_state.h
    ├── mavlink_msg_smart_battery_info.h
    ├── mavlink_msg_statustext.h
    ├── mavlink_msg_storage_information.h
    ├── mavlink_msg_supported_tunes.h
    ├── mavlink_msg_sys_status.h
    ├── mavlink_msg_system_time.h
    ├── mavlink_msg_terrain_check.h
    ├── mavlink_msg_terrain_data.h
    ├── mavlink_msg_terrain_report.h
    ├── mavlink_msg_terrain_request.h
    ├── mavlink_msg_time_estimate_to_target.h
    ├── mavlink_msg_timesync.h
    ├── mavlink_msg_trajectory_representation_bezier.h
    ├── mavlink_msg_trajectory_representation_waypoints.h
    ├── mavlink_msg_tunnel.h
    ├── mavlink_msg_uavcan_node_info.h
    ├── mavlink_msg_uavcan_node_status.h
    ├── mavlink_msg_utm_global_position.h
    ├── mavlink_msg_v2_extension.h
    ├── mavlink_msg_vfr_hud.h
    ├── mavlink_msg_vibration.h
    ├── mavlink_msg_vicon_position_estimate.h
    ├── mavlink_msg_video_stream_information.h
    ├── mavlink_msg_video_stream_status.h
    ├── mavlink_msg_vision_position_estimate.h
    ├── mavlink_msg_vision_speed_estimate.h
    ├── mavlink_msg_wheel_distance.h
    ├── mavlink_msg_wifi_config_ap.h
    ├── mavlink_msg_winch_status.h
    ├── mavlink_msg_wind_cov.h
    ├── testsuite.h
    └── version.h

```

我们生成命令里面指定的是common.xml，为什么还会生成standard和minimal呢，是因为common.xml include了standard.xml，而standard.xml又include了 minimal.xml。 
minimal standard common三个文件夹中的头文件都是根据对应 XML dialect 生成的。比如在common.h的开头就会看到  MAVLink comm protocol generated from common.xml，minimal.h的开头会看到MAVLink comm protocol generated from minimal.xml。  
下表是minimal.xml和standard.xml以及common.xml三者之间的关系。       

| 特性 | minimal.xml (最小消息集) | standard.xml (标准消息集) | common.xml (通用消息集) |
| :--- | :--- | :--- | :--- |
| **主要目的** | 建立并维持 MAVLink 网络连接的最低要求。 | 所有主流飞控和地面站都应实现的标准功能，确保基础兼容性。 | **最全面的通用消息库**，涵盖几乎所有常用无人机功能，是实际开发的首选。 |
| **核心消息** | 仅 `HEARTBEAT` (0) 一条消息。 | 包含 `minimal.xml`，并新增 `GLOBAL_POSITION_INT` (33) 和 `AUTOPILOT_VERSION` (148)。 | **包含 `standard.xml` 全部消息**，并新增了数百条消息，如 `COMMAND_LONG` (76)、`PARAM_REQUEST_LIST` (21)、`MISSION_ITEM` (39) 等。 |
| **主要枚举** | `MAV_TYPE`, `MAV_AUTOPILOT`, `MAV_STATE`, `MAV_MODE_FLAG` 等核心状态枚举。 | **继承** `minimal.xml` 的所有枚举，并**新增** `MAV_BOOL`, `MAV_PROTOCOL_CAPABILITY`, `FIRMWARE_VERSION_TYPE` 这3个枚举。 | **继承**全部，并定义了大量的枚举，如 `MAV_CMD`（命令）、`MAV_RESULT`（结果码）、`MAV_SEVERITY`（严重等级）、`MAV_FRAME`（坐标系）等。 |
| **适用场景** | 资源极度受限的设备（如外设），仅需报告自身存在。 | 绝大多数标准飞控与地面站的常规通信，需要基本遥测和版本信息。 | **任何正式开发**的飞控、地面站或机载计算机，用于任务、参数、命令等完整交互。 |
| **包含关系** | 基础层 | 包含 `minimal.xml` | **包含 `standard.xml`** (进而包含 `minimal.xml`) |


common文件夹/minimal文件夹/standard文件夹里的文件是下面这些  
```
mavlink.h
version.h
common.h 或 minimal.h / standard.h
一堆 mavlink_msg_xxx.h
testsuite.h
```
我们依次来看一下这些头文件  

`mavlink.h`是统一入口头文件   
在common.h里面有写

```
#ifndef MAVLINK_H
    #error Wrong include order: MAVLINK_COMMON.H MUST NOT BE DIRECTLY USED. Include mavlink.h from the same directory instead or set ALL AND EVERY defines from MAVLINK.H manually accordingly, including the #define MAVLINK_H call.
#endif
```
common.h 不希望你直接 include，正确方式是先 include mavlink.h，这样可以给用户一个稳定、统一、不会 include 错顺序的入口。

`version.h` 记录这套生成代码的版本信息    
    这套头文件是基于哪个 dialect 生成的
    生成时间是什么
    mavink v1还是mavlink v2
    当前 dialect 最大 payload 多大

`common.h` / `minimal.h`/ `standard.h`是对应 dialect 的聚合头文件，免得用户去一个个手动 include对应消息头文件。   

`mavlink_msg_xxx.h`是各个mavlink消息对应的头文件，里面是消息对应的结构体以及一些针对此消息的打包解析函数的定义。
```
mavlink_msg_xxx.h
│
├── 宏定义（MSG ID、长度、CRC_EXTRA 等）
├── typedef struct mavlink_xxx_t { ... }   ← Payload 结构体
│
├── mavlink_msg_xxx_pack()                 ← 打包
├── mavlink_msg_xxx_pack_chan()            ← 打包（指定通道）
├── mavlink_msg_xxx_encode()              ← 编码（Payload结构体输入）
├── mavlink_msg_xxx_encode_chan()         ← 编码（Payload结构体 + 通道）
│
├── mavlink_msg_xxx_send()               ← 发送（封装打包 + 发送的完整流程，需UART 支持）
├── mavlink_msg_xxx_send_buf()           ← 发送（外部 buffer）
│
├── mavlink_msg_xxx_get_field_yyy()      ← 直接获取mavlink_message_t消息payload中某个具体字段的值（多个这样的函数）
└── mavlink_msg_xxx_decode()             ← mavlink_message_t结构体解码到Payload结构体
```

`testsuite.h` 是跟着 dialect 一起生成的测试代码，自动验证这个 dialect 生成结果是否正确。  
 

在common文件夹，minimal文件夹和standard文件夹之外，也就是include文件夹根目录下的`protocol.h`、`mavlink_helpers.h`、`checksum.h`、`mavlink_types.h`、`mavlink_conversions.h`、`mavlink_sha256.h`、`mavlink_get_info.h`不是基于.xml文件生成的。  

**mavlink这些头文件的核心设计原则就是，对于所有payload消息类型而言公共通用的函数和类型定义放在include文件夹根目录下的头文件里，也就是protocol.h、mavlink_helpers.h、checksum.h、mavlink_types.h、mavlink_conversions.h、mavlink_sha256.h、mavlink_get_info.h，对于每个payload消息类型而言，特有的函数和类型定义就放在mavlink_msg_xxx.h里，也就是通过XML文件生成。本身从代码层面公共都要用的函数没必要都放所有mavlink_msg_xxx.h里面写一遍，统一放到一个头文件里面调用就行了。  ** 

所以include根目录下的头文件主要实现的是完整协议帧的定义，完整协议帧打包和解析函数的实现(不含payload的打包和payload内部字段解析)，因为这些对payload内部的各种Message而言操作是相同的。  
这个基于功能的分类归类不完全绝对，但大部分是的，有助于我们理解，少部分情况则是，protocol.h里面会有一些payload打包和解析用到的公共拷贝函数，而mavlink_msg_xxx.h里也有借助于mavlink_helpers.h里的mavlink_finalize_message函数实现的针对此种消息的完整mavlink消息帧打包函数，总体核心原则还是看这个函数是公共的还是某种payload消息特有的。  
在不严格的意义下我们可以归纳出此图，主要是为了方便理解，但是严格意义下还有少部分情况不是，如上面所说，mavlink_msg_xxx.h里就有完整mavlink协议帧的打包函数，但也是基于mavlink_helpers.h里公共打包函数实现的，protocol.h里面会有一些payload打包和解析用到的公共拷贝函数，但是这些之外的大部分函数是符合下面这张图的。mavlink这些头文件设置或者说一个函数或者类型放在哪里的头文件的核心原则还是说看这个函数或者类型是不是公共的，是的话就不用XML生成放根目录头文件下，不是的话，也就是和payload里不同Message深度绑定了的，就XML文件生成，这个标准可以认为是真正通用成立的，没有什么少数特例。    
![输入图片说明](picture/2026-04-19%2015-24-27%E5%B1%8F%E5%B9%95%E6%88%AA%E5%9B%BE.png)  

include根目录下的头文件的关系图如下，除开mavlink_get_info.h(mavlink_get_info.h 的作用是，为 MAVLink 提供按消息 ID 或消息名查询消息信息的函数。它一般不是协议收发必需部分，是可选组件，通过宏控制启用)外，都是用来实现mavlink关键的打包和解析函数的，而这其中的核心函数是mavlink_helpers.h，里面实现了mavlink关键的打包和解析函数，mavlink_helpers.h包含了checksum.h、 mavlink_sha256.h、 mavlink_conversions.h、 mavlink_types.h，mavlink_sha256.h、mavlink_conversions.h、checksum.h可以认为都是一些工具函数。  
mavlink_types.h里面是一些结构体，枚举等的定义，包括解析函数用到了一些结构体和枚举的定义也都是在里面。   
checksum.h里面就是crc校验相关函数定义。   
mavlink_conversions.h里面是四元数、欧拉角，旋转矩阵的相互转换函数。   
mavlink_sha256.h里面是SHA-256哈希算法的实现，SHA-256哈希算法是用于MAVLink消息签名功能，提供消息认证和防篡改。   
这些工具函数都是供mavlink_helpers.h使用的。   
![输入图片说明](picture/2026-04-20%2008-52-42%E5%B1%8F%E5%B9%95%E6%88%AA%E5%9B%BE.png)

mavlink_helpers.h之所以起这个名字，意思是帮助你用mavlink的，因为mavlink库关键是消息定义，包括总的mavlink消息和payload部分的各个Message，mavlink_helpers.h因为主要是一些打包和解析函数，理论上这些函数你也可以自己写，mavlink也可以不提供，protocol.h里面也写了允许用户提供自己的 mavlink_helpers.h 实现（ /* decls in sync with those in mavlink_helpers.h */）。而protocol.h包含了mavlink_helpers.h里面的打包解析函数的声明，并且include了mavlink_helpers.h，所以protocol.h可以认为是mavlink_helpers.h，mavlink_types.h，checksum.h，mavlink_conversions.h，mavlink_sha256.h这几个头文件的总代理，要用这些头文件（其实就是mavlink_helpers.h）里面实现的打包解析函数只需要包含protocol.h就可以了，为什么叫protocol.h呢，  
mavlink完整协议帧的格式mavlink_message_t是在mavlink_types.h里面定义的，形成完整协议帧 mavlink_finalize_message_buffer（把一个“已经填好消息 ID 和 payload 的 mavlink_message_t”，补全成一个可以直接发送的 MAVLink 数据包），形成可以发送的整形数组mavlink_msg_to_send_buffer，解析出完整协议帧 mavlink_frame_char_buffer ，都是在mavlink_helpers.h里实现，这些通过protocol.h访问，所以protocol.h里面集成了对完整mavlink协议帧的操作函数，最终形成完整mavlink报文，解析出完整mavlink报文，都需要靠调用protocol.h，所以可以认为protocol.h是mavlink完整协议层面的函数入口，所以命名为protocol.h。
也就是，根目录下的protocol.h、mavlink_helpers.h、checksum.h、mavlink_types.h、mavlink_conversions.h、mavlink_sha256.h它们不单单是公共通用函数，而且是mavlink协议帧的完整实现函数。而common,standard,minimal文件夹中的mavlink_msg_xxx.h主要是处理payload部分的函数，对于各个msg而言是各不相同的，需要XML文件生成。  

对于protocol.h，它除了include了mavlink_helpers.h外，还含有一些mavlink_msg_xxx.h里在打包和解析payload时所要用的一些公共拷贝函数，而且考虑到了拷贝函数会遇到的大小端（大小端是字节序，像payload这种多字节字段就会面临大小端的问题）和平台是否支持非对齐访问这两种情况，所以一种拷贝给了三种实现，如下面所示，这也是尽可能把所有公共函数都放到protocol.h里以及它include的头文件里，这样用的时候只需要include一个protocol.h就可以了。  

protocol.h  
```
/* --------------------------------------------------------------------------
 * 数据序列化宏：将各种类型写入缓冲区指定偏移处
 * -------------------------------------------------------------------------- */

/* 单字节类型直接赋值即可 */
#define _mav_put_uint8_t(buf, wire_offset, b) buf[wire_offset] = (uint8_t)b
#define _mav_put_int8_t(buf, wire_offset, b)  buf[wire_offset] = (int8_t)b
#define _mav_put_char(buf, wire_offset, b)    buf[wire_offset] = b

#if MAVLINK_NEED_BYTE_SWAP
/* 需要字节交换的平台：调用对应的 swap 函数 */
#define _mav_put_uint16_t(buf, wire_offset, b) byte_swap_2(&buf[wire_offset], (const char *)&b)
#define _mav_put_int16_t(buf, wire_offset, b)  byte_swap_2(&buf[wire_offset], (const char *)&b)
#define _mav_put_uint32_t(buf, wire_offset, b) byte_swap_4(&buf[wire_offset], (const char *)&b)
#define _mav_put_int32_t(buf, wire_offset, b)  byte_swap_4(&buf[wire_offset], (const char *)&b)
#define _mav_put_uint64_t(buf, wire_offset, b) byte_swap_8(&buf[wire_offset], (const char *)&b)
#define _mav_put_int64_t(buf, wire_offset, b)  byte_swap_8(&buf[wire_offset], (const char *)&b)
#define _mav_put_float(buf, wire_offset, b)    byte_swap_4(&buf[wire_offset], (const char *)&b)
#define _mav_put_double(buf, wire_offset, b)   byte_swap_8(&buf[wire_offset], (const char *)&b)

#elif !MAVLINK_ALIGNED_FIELDS
/* 不支持非对齐访问的平台：使用逐字节拷贝 */
#define _mav_put_uint16_t(buf, wire_offset, b) byte_copy_2(&buf[wire_offset], (const char *)&b)
#define _mav_put_int16_t(buf, wire_offset, b)  byte_copy_2(&buf[wire_offset], (const char *)&b)
#define _mav_put_uint32_t(buf, wire_offset, b) byte_copy_4(&buf[wire_offset], (const char *)&b)
#define _mav_put_int32_t(buf, wire_offset, b)  byte_copy_4(&buf[wire_offset], (const char *)&b)
#define _mav_put_uint64_t(buf, wire_offset, b) byte_copy_8(&buf[wire_offset], (const char *)&b)
#define _mav_put_int64_t(buf, wire_offset, b)  byte_copy_8(&buf[wire_offset], (const char *)&b)
#define _mav_put_float(buf, wire_offset, b)    byte_copy_4(&buf[wire_offset], (const char *)&b)
#define _mav_put_double(buf, wire_offset, b)   byte_copy_8(&buf[wire_offset], (const char *)&b)

#else
/* 理想情况：平台支持非对齐访问且字节序一致，直接通过指针赋值 */
#define _mav_put_uint16_t(buf, wire_offset, b) *(uint16_t *)&buf[wire_offset] = b
#define _mav_put_int16_t(buf, wire_offset, b)  *(int16_t *)&buf[wire_offset] = b
#define _mav_put_uint32_t(buf, wire_offset, b) *(uint32_t *)&buf[wire_offset] = b
#define _mav_put_int32_t(buf, wire_offset, b)  *(int32_t *)&buf[wire_offset] = b
#define _mav_put_uint64_t(buf, wire_offset, b) *(uint64_t *)&buf[wire_offset] = b
#define _mav_put_int64_t(buf, wire_offset, b)  *(int64_t *)&buf[wire_offset] = b
#define _mav_put_float(buf, wire_offset, b)    *(float *)&buf[wire_offset] = b
#define _mav_put_double(buf, wire_offset, b)   *(double *)&buf[wire_offset] = b
#endif

/* --------------------------------------------------------------------------
 * 数据反序列化宏：从消息载荷中读取各种类型
 * -------------------------------------------------------------------------- */

/* 单字节类型直接读取 */
#define _MAV_RETURN_char(msg, wire_offset)             (char)_MAV_PAYLOAD(msg)[wire_offset]
#define _MAV_RETURN_int8_t(msg, wire_offset)   (int8_t)_MAV_PAYLOAD(msg)[wire_offset]
#define _MAV_RETURN_uint8_t(msg, wire_offset) (uint8_t)_MAV_PAYLOAD(msg)[wire_offset]

#if MAVLINK_NEED_BYTE_SWAP
/* 需要字节交换的平台：调用对应的 swap 函数读取 */
#define _MAV_MSG_RETURN_TYPE(TYPE, SIZE) \
static inline TYPE _MAV_RETURN_## TYPE(const mavlink_message_t *msg, uint8_t ofs) \
{ TYPE r; byte_swap_## SIZE((char*)&r, &_MAV_PAYLOAD(msg)[ofs]); return r; }

_MAV_MSG_RETURN_TYPE(uint16_t, 2)
_MAV_MSG_RETURN_TYPE(int16_t,  2)
_MAV_MSG_RETURN_TYPE(uint32_t, 4)
_MAV_MSG_RETURN_TYPE(int32_t,  4)
_MAV_MSG_RETURN_TYPE(uint64_t, 8)
_MAV_MSG_RETURN_TYPE(int64_t,  8)
_MAV_MSG_RETURN_TYPE(float,    4)
_MAV_MSG_RETURN_TYPE(double,   8)

#elif !MAVLINK_ALIGNED_FIELDS
/* 不支持非对齐访问：使用逐字节拷贝读取 */
#define _MAV_MSG_RETURN_TYPE(TYPE, SIZE) \
static inline TYPE _MAV_RETURN_## TYPE(const mavlink_message_t *msg, uint8_t ofs) \
{ TYPE r; byte_copy_## SIZE((char*)&r, &_MAV_PAYLOAD(msg)[ofs]); return r; }

_MAV_MSG_RETURN_TYPE(uint16_t, 2)
_MAV_MSG_RETURN_TYPE(int16_t,  2)
_MAV_MSG_RETURN_TYPE(uint32_t, 4)
_MAV_MSG_RETURN_TYPE(int32_t,  4)
_MAV_MSG_RETURN_TYPE(uint64_t, 8)
_MAV_MSG_RETURN_TYPE(int64_t,  8)
_MAV_MSG_RETURN_TYPE(float,    4)
_MAV_MSG_RETURN_TYPE(double,   8)

#else
/* 理想情况：直接通过指针解引用读取 */
#define _MAV_MSG_RETURN_TYPE(TYPE) \
static inline TYPE _MAV_RETURN_## TYPE(const mavlink_message_t *msg, uint8_t ofs) \
{ return *(const TYPE *)(&_MAV_PAYLOAD(msg)[ofs]);}

_MAV_MSG_RETURN_TYPE(uint16_t)
_MAV_MSG_RETURN_TYPE(int16_t)
_MAV_MSG_RETURN_TYPE(uint32_t)
_MAV_MSG_RETURN_TYPE(int32_t)
_MAV_MSG_RETURN_TYPE(uint64_t)
_MAV_MSG_RETURN_TYPE(int64_t)
_MAV_MSG_RETURN_TYPE(float)
_MAV_MSG_RETURN_TYPE(double)
#endif // MAVLINK_NEED_BYTE_SWAP
```


mavlink库的头文件的调用关系可以整理成下图所示  
![输入图片说明](picture/2026-04-20%2011-24-54%E5%B1%8F%E5%B9%95%E6%88%AA%E5%9B%BE.png)
我们在上图基础上删掉一些不重要或者非必要的头文件，可以让我们对mavlink头文件的结构看得更为清晰   
![输入图片说明](picture/2026-04-18%2022-26-24%E5%B1%8F%E5%B9%95%E6%88%AA%E5%9B%BE.png)



### 2.3 mavlink库简单使用示例

#### 2.3.1 mavlink心跳包 
MAVLink心跳包（Heartbeat Message）是MAVLink协议中最核心、最基础的连接与状态广播消息。 它的主要功能是在无人机系统（如飞控、地面站等）之间建立连接并维护通信状态。  

心跳包的消息ID为 `0`，其数据载荷（Payload）由6个字段构成。

https://mavlink.io/zh/messages/common.html  
![输入图片说明](picture/2026-04-13%2007-05-53%E5%B1%8F%E5%B9%95%E6%88%AA%E5%9B%BE.png)
下面说明各字段的含义
##### type  
设备类型  
https://mavlink.io/zh/messages/common.html#MAV_TYPE  

| 值 | Name | 描述 |
| --- | --- | --- |
| 0 | MAV_TYPE_GENERIC | 通用微型飞行器 |
| 1 | MAV_TYPE_FIXED_WING | 固定翼。 |
| 2 | MAV_TYPE_QUADROTOR | 四旋翼 |
| 3 | MAV_TYPE_COAXIAL | 共轴直升机 |
| 4 | MAV_TYPE_HELICOPTER | 带尾桨的普通直升机。 |
| 5 | MAV_TYPE_ANTENNA_TRACKER | 地面安装 |
| 6 | MAV_TYPE_GCS | 操作员控制单元/地面站 |
| 7 | MAV_TYPE_AIRSHIP | 可控飞艇 |
| 8 | MAV_TYPE_FREE_BALLOON | 不可控的热气球 |
| 9 | MAV_TYPE_ROCKET | 火箭 |
| 10 | MAV_TYPE_GROUND_ROVER | 地面小车 |
| 11 | MAV_TYPE_SURFACE_BOAT | 水面舰艇，小船，轮船 |
| 12 | MAV_TYPE_SUBMARINE | 潜艇 |
| 13 | MAV_TYPE_HEXAROTOR | 六旋翼 |
| 14 | MAV_TYPE_OCTOROTOR | 八旋翼 |
| 15 | MAV_TYPE_TRICOPTER | Tricopter |
| 16 | MAV_TYPE_FLAPPING_WING | Flapping wing |
| 17 | MAV_TYPE_KITE | Kite |
| 18 | MAV_TYPE_ONBOARD_CONTROLLER | Onboard companion controller |
| 19 | MAV_TYPE_VTOL_TAILSITTER_DUOROTOR | Two-rotor Tailsitter VTOL that additionally uses control surfaces in vertical operation. Note, value previously named MAV_TYPE_VTOL_DUOROTOR. |
| 20 | MAV_TYPE_VTOL_TAILSITTER_QUADROTOR | Quad-rotor Tailsitter VTOL using a V-shaped quad config in vertical operation. Note: value previously named MAV_TYPE_VTOL_QUADROTOR. |
| 21 | MAV_TYPE_VTOL_TILTROTOR | Tiltrotor VTOL. Fuselage and wings stay (nominally) horizontal in all flight phases. It able to tilt (some) rotors to provide thrust in cruise flight. |
| 22 | MAV_TYPE_VTOL_FIXEDROTOR | VTOL with separate fixed rotors for hover and cruise flight. Fuselage and wings stay (nominally) horizontal in all flight phases. |
| 23 | MAV_TYPE_VTOL_TAILSITTER | Tailsitter VTOL. Fuselage and wings orientation changes depending on flight phase: vertical for hover, horizontal for cruise. Use more specific VTOL MAV_TYPE_VTOL_TAILSITTER_DUOROTOR or MAV_TYPE_VTOL_TAILSITTER_QUADROTOR if appropriate. |
| 24 | MAV_TYPE_VTOL_TILTWING | Tiltwing VTOL. Fuselage stays horizontal in all flight phases. The whole wing, along with any attached engine, can tilt between vertical and horizontal mode. |
| 25 | MAV_TYPE_VTOL_RESERVED5 | VTOL reserved 5 |
| 26 | MAV_TYPE_GIMBAL | Gimbal |
| 27 | MAV_TYPE_ADSB | ADSB system |
| 28 | MAV_TYPE_PARAFOIL | Steerable, nonrigid airfoil |
| 29 | MAV_TYPE_DODECAROTOR | Dodecarotor |
| 30 | MAV_TYPE_CAMERA | Camera |
| 31 | MAV_TYPE_CHARGING_STATION | Charging station |
| 32 | MAV_TYPE_FLARM | FLARM collision avoidance system |
| 33 | MAV_TYPE_SERVO | Servo |
| 34 | MAV_TYPE_ODID | Open Drone ID. See https://mavlink.io/en/services/opendroneid.html. |
| 35 | MAV_TYPE_DECAROTOR | Decarotor |
| 36 | MAV_TYPE_BATTERY | Battery |
| 37 | MAV_TYPE_PARACHUTE | Parachute |
| 38 | MAV_TYPE_LOG | Log |
| 39 | MAV_TYPE_OSD | OSD |
| 40 | MAV_TYPE_IMU | IMU |
| 41 | MAV_TYPE_GPS | GPS |
| 42 | MAV_TYPE_WINCH | Winch |
| 43 | MAV_TYPE_GENERIC_MULTIROTOR | Generic multirotor that does not fit into a specific type or whose type is unknown |
| 44 | MAV_TYPE_ILLUMINATOR | Illuminator. An illuminator is a light source that is used for lighting up dark areas external to the system: e.g. a torch or searchlight (as opposed to a light source for illuminating the system itself, e.g. an indicator light). |
| 45 | MAV_TYPE_SPACECRAFT_ORBITER | Orbiter spacecraft. Includes satellites orbiting terrestrial and extra-terrestrial bodies. Follows NASA Spacecraft Classification. |
| 46 | MAV_TYPE_GROUND_QUADRUPED | A generic four-legged ground vehicle (e.g., a robot dog). |
| 47 | MAV_TYPE_VTOL_GYRODYNE | VTOL hybrid of helicopter and autogyro. It has a main rotor for lift and separate propellers for forward flight. The rotor must be powered for hover but can autorotate in cruise flight. See: https://en.wikipedia.org/wiki/Gyrodyne |
| 48 | MAV_TYPE_GRIPPER | Gripper |
| 49 | MAV_TYPE_RADIO | Radio |


常见取值：

    1: MAV_TYPE_FIXED_WING (固定翼)
    2: MAV_TYPE_QUADROTOR (四旋翼)
    6: MAV_TYPE_GCS (地面站)
    13: MAV_TYPE_HEXAROTOR (六旋翼)
    30: MAV_TYPE_GIMBAL (吊舱/云台)

##### autopilot
飞控固件  
解析心跳包的custom_mode时需要知道是PX4还是APM（因为不同固件比如PX4和APM定义的custom_mode是不同的），就是靠心跳包的这个字段。    
https://mavlink.io/zh/messages/common.html#MAV_AUTOPILOT  
![输入图片说明](picture/2026-04-15%2008-59-04%E5%B1%8F%E5%B9%95%E6%88%AA%E5%9B%BE.png)
常见取值：

    3: MAV_AUTOPILOT_ARDUPILOTMEGA (ArduPilot/APM)
    12: MAV_AUTOPILOT_PX4 (PX4 固件)

##### base_mode和custom_mode

对于base_mode和custom_mode，我曾经专门写过一篇博客: mavlink中的base_mode和custom_mode，https://blog.csdn.net/sinat_16643223/article/details/139717355 。
base_mode和custom_mode是 mavlink 心跳包中很重要的组成部分，用来反应无人机当前的模式状态。QGC地面站如何知道无人机当前是否解锁，处于什么飞行模式，就是依靠心跳包里的base_mode和custom_mode，/mavros/state话题里的一些状态项的值，也是来自于心跳包里的base_mode和custom_mode。同时我们用QGC进行无人机的模式切换，QGC发送的是SET_MODE这个mavlink消息给飞控，SET_MODE(#11) mavlink消息里面其实主要就是base_mode和custom_mode这两项。

base_mode是一个uint8_t类型，里面有8个Bit位，每个bit位对应的含义如下，在MAV_MODE_FLAG里面有定义。  
https://mavlink.io/zh/messages/common.html#MAV_MODE_FLAG  
![输入图片说明](picture/2026-04-15%2012-06-03%E5%B1%8F%E5%B9%95%E6%88%AA%E5%9B%BE.png)

| 值 | Name | 描述 |
|---:|---|---|
| 1 | MAV_MODE_FLAG_CUSTOM_MODE_ENABLED | 启用了系统自定义模式。当使用该标志启用自定义模式时，其他所有标志都应被忽略。 |
| 2 | MAV_MODE_FLAG_TEST_ENABLED | 系统启用了测试模式。该标志仅用于临时性的系统测试，不应用于稳定实现。 |
| 4 | MAV_MODE_FLAG_AUTO_ENABLED | 启用了自动模式，系统会自行寻找目标位置。是否设置 Guided 标志取决于具体实现。 |
| 8 | MAV_MODE_FLAG_GUIDED_ENABLED | 启用了引导模式，系统按照航点 / 任务项飞行。 |
| 16 | MAV_MODE_FLAG_STABILIZE_ENABLED | 系统对姿态（以及可选的位置）进行电子稳定控制。但仍需要进一步的控制输入来实现移动。 |
| 32 | MAV_MODE_FLAG_HIL_ENABLED | 启用了硬件在环（HIL）仿真。所有电机 / 执行器都会被阻止动作，但内部软件保持完全运行。 |
| 64 | MAV_MODE_FLAG_MANUAL_INPUT_ENABLED | 启用了遥控输入。 |
| 128 | MAV_MODE_FLAG_SAFETY_ARMED | MAV 安全状态设为已解锁（armed）。电机已启用 / 正在运行 / 可以启动，具备起飞准备。附加说明：当该标志在命令 `MAV_CMD_DO_SET_MODE` 中发送时应被忽略，应改用 `MAV_CMD_COMPONENT_ARM_DISARM`。不过，该标志仍可用于上报当前的解锁状态。 |

base_mode的MAV_MODE_FLAG_CUSTOM_MODE_ENABLED标志位一般置1，至少用PX4时是这样的，因为实际使用的是custom_mode里面的模式。MAVLink最初设计了几种标准的飞行模式，但随着开源飞控（如PX4、ArduPilot）的发展，标准模式已经不够用。当这个标志位被设置为1时，表示无人机此刻正处于“飞控特有的自定义模式”中。此时，其他关于飞行模式的Flag通常起辅助作用（如MAV_MODE_FLAG_AUTO_ENABLED，MAV_MODE_FLAG_GUIDED_ENABLED这些），地面站（如QGroundControl、Mission Planner）会去读取心跳包里的另一个专属字段 custom_mode（一个32位的整数）来判断无人机真正具体的飞行模式（如定点POSCTL模式，offboard模式等）。      

注意PX4和APM都有各自定义好的custom_mode，是不一样的，比如下图是APM定义的custom_mode，可以和下面PX4的custom_mode对比一下，是不一样的。因为个人目前用PX4居多，所以就讲PX4的custom_mode。所以在解析心跳包的custom_mode前需要知道发送方的飞控固件是哪种，这个就是靠心跳包中的autopilot字段获得发送方的飞控固件类型。  
http://wiki.ros.org/mavros/CustomModes  
![输入图片说明](picture/202604202121.png)

目前20260415最新PX4 main分支代码中的custom_mode。
PX4代码是 https://github.com/PX4/PX4-Autopilot/tree/bd939f087f0863897ec78125580c0541dd2b3950 这个版本的  
PX4-Autopilot-main/src/modules/commander/px4_custom_mode.h  
```
enum PX4_CUSTOM_MAIN_MODE {
	PX4_CUSTOM_MAIN_MODE_MANUAL = 1,
	PX4_CUSTOM_MAIN_MODE_ALTCTL,
	PX4_CUSTOM_MAIN_MODE_POSCTL,
	PX4_CUSTOM_MAIN_MODE_AUTO,
	PX4_CUSTOM_MAIN_MODE_ACRO,
	PX4_CUSTOM_MAIN_MODE_OFFBOARD,
	PX4_CUSTOM_MAIN_MODE_STABILIZED,
	PX4_CUSTOM_MAIN_MODE_RATTITUDE_LEGACY,
	PX4_CUSTOM_MAIN_MODE_SIMPLE, /* unused, but reserved for future use */
	PX4_CUSTOM_MAIN_MODE_TERMINATION,
	PX4_CUSTOM_MAIN_MODE_ALTITUDE_CRUISE
};

enum PX4_CUSTOM_SUB_MODE_AUTO {
	PX4_CUSTOM_SUB_MODE_AUTO_READY = 1,
	PX4_CUSTOM_SUB_MODE_AUTO_TAKEOFF,
	PX4_CUSTOM_SUB_MODE_AUTO_LOITER,
	PX4_CUSTOM_SUB_MODE_AUTO_MISSION,
	PX4_CUSTOM_SUB_MODE_AUTO_RTL,
	PX4_CUSTOM_SUB_MODE_AUTO_LAND,
	PX4_CUSTOM_SUB_MODE_AUTO_RESERVED_DO_NOT_USE, // was PX4_CUSTOM_SUB_MODE_AUTO_RTGS, deleted 2020-03-05
	PX4_CUSTOM_SUB_MODE_AUTO_FOLLOW_TARGET,
	PX4_CUSTOM_SUB_MODE_AUTO_PRECLAND,
	PX4_CUSTOM_SUB_MODE_AUTO_VTOL_TAKEOFF,
	PX4_CUSTOM_SUB_MODE_EXTERNAL1,
	PX4_CUSTOM_SUB_MODE_EXTERNAL2,
	PX4_CUSTOM_SUB_MODE_EXTERNAL3,
	PX4_CUSTOM_SUB_MODE_EXTERNAL4,
	PX4_CUSTOM_SUB_MODE_EXTERNAL5,
	PX4_CUSTOM_SUB_MODE_EXTERNAL6,
	PX4_CUSTOM_SUB_MODE_EXTERNAL7,
	PX4_CUSTOM_SUB_MODE_EXTERNAL8,
};

enum PX4_CUSTOM_SUB_MODE_POSCTL {
	PX4_CUSTOM_SUB_MODE_POSCTL_POSCTL = 0,
	PX4_CUSTOM_SUB_MODE_POSCTL_ORBIT,
	PX4_CUSTOM_SUB_MODE_POSCTL_SLOW
};

union px4_custom_mode {
	struct {
		uint16_t reserved;
		uint8_t main_mode;
		uint8_t sub_mode;
	};
	uint32_t data;
	float data_float;
	struct {
		uint16_t reserved_hl;
		uint16_t custom_mode_hl;
	};
};

#ifdef DEFINE_GET_PX4_CUSTOM_MODE
#include <uORB/topics/vehicle_status.h>

static inline union px4_custom_mode get_px4_custom_mode(uint8_t nav_state)
{
	union px4_custom_mode custom_mode;
	custom_mode.data = 0;

	switch (nav_state) {
	case vehicle_status_s::NAVIGATION_STATE_MANUAL:
		custom_mode.main_mode = PX4_CUSTOM_MAIN_MODE_MANUAL;
		break;

	case vehicle_status_s::NAVIGATION_STATE_ALTCTL:
		custom_mode.main_mode = PX4_CUSTOM_MAIN_MODE_ALTCTL;
		break;

	case vehicle_status_s::NAVIGATION_STATE_ALTITUDE_CRUISE:
		custom_mode.main_mode = PX4_CUSTOM_MAIN_MODE_ALTITUDE_CRUISE;
		break;

	case vehicle_status_s::NAVIGATION_STATE_POSCTL:
		custom_mode.main_mode = PX4_CUSTOM_MAIN_MODE_POSCTL;
		break;

	case vehicle_status_s::NAVIGATION_STATE_POSITION_SLOW:
		custom_mode.main_mode = PX4_CUSTOM_MAIN_MODE_POSCTL;
		custom_mode.sub_mode = PX4_CUSTOM_SUB_MODE_POSCTL_SLOW;
		break;

	case vehicle_status_s::NAVIGATION_STATE_AUTO_MISSION:
		custom_mode.main_mode = PX4_CUSTOM_MAIN_MODE_AUTO;
		custom_mode.sub_mode = PX4_CUSTOM_SUB_MODE_AUTO_MISSION;
		break;

	case vehicle_status_s::NAVIGATION_STATE_AUTO_LOITER:
		custom_mode.main_mode = PX4_CUSTOM_MAIN_MODE_AUTO;
		custom_mode.sub_mode = PX4_CUSTOM_SUB_MODE_AUTO_LOITER;
		break;

	case vehicle_status_s::NAVIGATION_STATE_AUTO_RTL:
		custom_mode.main_mode = PX4_CUSTOM_MAIN_MODE_AUTO;
		custom_mode.sub_mode = PX4_CUSTOM_SUB_MODE_AUTO_RTL;
		break;

	case vehicle_status_s::NAVIGATION_STATE_ACRO:
		custom_mode.main_mode = PX4_CUSTOM_MAIN_MODE_ACRO;
		break;

	case vehicle_status_s::NAVIGATION_STATE_DESCEND:
		custom_mode.main_mode = PX4_CUSTOM_MAIN_MODE_AUTO;
		custom_mode.sub_mode = PX4_CUSTOM_SUB_MODE_AUTO_LAND;
		break;

	case vehicle_status_s::NAVIGATION_STATE_TERMINATION:
		custom_mode.main_mode = PX4_CUSTOM_MAIN_MODE_TERMINATION;
		break;

	case vehicle_status_s::NAVIGATION_STATE_OFFBOARD:
		custom_mode.main_mode = PX4_CUSTOM_MAIN_MODE_OFFBOARD;
		break;

	case vehicle_status_s::NAVIGATION_STATE_STAB:
		custom_mode.main_mode = PX4_CUSTOM_MAIN_MODE_STABILIZED;
		break;

	case vehicle_status_s::NAVIGATION_STATE_AUTO_TAKEOFF:
		custom_mode.main_mode = PX4_CUSTOM_MAIN_MODE_AUTO;
		custom_mode.sub_mode = PX4_CUSTOM_SUB_MODE_AUTO_TAKEOFF;
		break;

	case vehicle_status_s::NAVIGATION_STATE_AUTO_LAND:
		custom_mode.main_mode = PX4_CUSTOM_MAIN_MODE_AUTO;
		custom_mode.sub_mode = PX4_CUSTOM_SUB_MODE_AUTO_LAND;
		break;

	case vehicle_status_s::NAVIGATION_STATE_AUTO_FOLLOW_TARGET:
		custom_mode.main_mode = PX4_CUSTOM_MAIN_MODE_AUTO;
		custom_mode.sub_mode = PX4_CUSTOM_SUB_MODE_AUTO_FOLLOW_TARGET;
		break;

	case vehicle_status_s::NAVIGATION_STATE_AUTO_PRECLAND:
		custom_mode.main_mode = PX4_CUSTOM_MAIN_MODE_AUTO;
		custom_mode.sub_mode = PX4_CUSTOM_SUB_MODE_AUTO_PRECLAND;
		break;

	case vehicle_status_s::NAVIGATION_STATE_ORBIT:
		custom_mode.main_mode = PX4_CUSTOM_MAIN_MODE_POSCTL;
		custom_mode.sub_mode = PX4_CUSTOM_SUB_MODE_POSCTL_ORBIT;
		break;

	case vehicle_status_s::NAVIGATION_STATE_AUTO_VTOL_TAKEOFF:
		custom_mode.main_mode = PX4_CUSTOM_MAIN_MODE_AUTO;
		custom_mode.sub_mode = PX4_CUSTOM_SUB_MODE_AUTO_VTOL_TAKEOFF;
		break;

	case vehicle_status_s::NAVIGATION_STATE_EXTERNAL1:
		custom_mode.main_mode = PX4_CUSTOM_MAIN_MODE_AUTO;
		custom_mode.sub_mode = PX4_CUSTOM_SUB_MODE_EXTERNAL1;
		break;

	case vehicle_status_s::NAVIGATION_STATE_EXTERNAL2:
		custom_mode.main_mode = PX4_CUSTOM_MAIN_MODE_AUTO;
		custom_mode.sub_mode = PX4_CUSTOM_SUB_MODE_EXTERNAL2;
		break;

	case vehicle_status_s::NAVIGATION_STATE_EXTERNAL3:
		custom_mode.main_mode = PX4_CUSTOM_MAIN_MODE_AUTO;
		custom_mode.sub_mode = PX4_CUSTOM_SUB_MODE_EXTERNAL3;
		break;

	case vehicle_status_s::NAVIGATION_STATE_EXTERNAL4:
		custom_mode.main_mode = PX4_CUSTOM_MAIN_MODE_AUTO;
		custom_mode.sub_mode = PX4_CUSTOM_SUB_MODE_EXTERNAL4;
		break;

	case vehicle_status_s::NAVIGATION_STATE_EXTERNAL5:
		custom_mode.main_mode = PX4_CUSTOM_MAIN_MODE_AUTO;
		custom_mode.sub_mode = PX4_CUSTOM_SUB_MODE_EXTERNAL5;
		break;

	case vehicle_status_s::NAVIGATION_STATE_EXTERNAL6:
		custom_mode.main_mode = PX4_CUSTOM_MAIN_MODE_AUTO;
		custom_mode.sub_mode = PX4_CUSTOM_SUB_MODE_EXTERNAL6;
		break;

	case vehicle_status_s::NAVIGATION_STATE_EXTERNAL7:
		custom_mode.main_mode = PX4_CUSTOM_MAIN_MODE_AUTO;
		custom_mode.sub_mode = PX4_CUSTOM_SUB_MODE_EXTERNAL7;
		break;

	case vehicle_status_s::NAVIGATION_STATE_EXTERNAL8:
		custom_mode.main_mode = PX4_CUSTOM_MAIN_MODE_AUTO;
		custom_mode.sub_mode = PX4_CUSTOM_SUB_MODE_EXTERNAL8;
		break;
	}

	return custom_mode;
}
```

由上面整理可得每种custom_mode对应的main_mode和sub_mode的值  
| custom_mode  | main_mode | sub_mode |
|---|---:|---:|
| MANUAL | 1 | 0 |
| ALTCTL | 2 | 0 |
| ALTITUDE_CRUISE | 11 | 0 |
| POSCTL | 3 | 0 |
| POSCTL_SLOW | 3 | 2 |
| POSCTL_ORBIT | 3 | 1 |
| AUTO_MISSION | 4 | 4 |
| AUTO_LOITER | 4 | 3 |
| AUTO_RTL | 4 | 5 |
| AUTO_TAKEOFF | 4 | 2 |
| AUTO_LAND | 4 | 6 |
| AUTO_FOLLOW_TARGET | 4 | 8 |
| AUTO_PRECLAND | 4 | 9 |
| AUTO_VTOL_TAKEOFF | 4 | 10 |
| AUTO_EXTERNAL1 | 4 | 11 |
| AUTO_EXTERNAL2 | 4 | 12 |
| AUTO_EXTERNAL3 | 4 | 13 |
| AUTO_EXTERNAL4 | 4 | 14 |
| AUTO_EXTERNAL5 | 4 | 15 |
| AUTO_EXTERNAL6 | 4 | 16 |
| AUTO_EXTERNAL7 | 4 | 17 |
| AUTO_EXTERNAL8 | 4 | 18 |
| ACRO | 5 | 0 |
| OFFBOARD | 6 | 0 |
| STABILIZED | 7 | 0 |
| TERMINATION | 10 | 0 |


再结合  
PX4-Autopilot-main/src/modules/mavlink/streams/HEARTBEAT.hpp
```
			// uint32_t custom_mode - Bitfield for autopilot-specific flags
			union px4_custom_mode custom_mode = get_px4_custom_mode(vehicle_status.nav_state_display);  

			mavlink_msg_heartbeat_send(_mavlink->get_channel(), _mavlink->get_system_type(), MAV_AUTOPILOT_PX4,
						   base_mode, custom_mode.data, system_status);
```

可以推出，PX4发出的心跳包中custom_mode的值实际为  

```
uint32 custom_mode = (main_mode<<16)|(sub_mode<<24);  
```
理解清楚这个的关键就在于
PX4-Autopilot-main/src/modules/commander/px4_custom_mode.h  
```
union px4_custom_mode {
	struct {
		uint16_t reserved;
		uint8_t main_mode;
		uint8_t sub_mode;
	};
	uint32_t data;
	float data_float;
	struct {
		uint16_t reserved_hl;
		uint16_t custom_mode_hl;
	};
};
```
union（联合体）的特点是：  
    所有成员共用同一块内存  
    联合体大小等于其最大成员的大小  
    给某个成员赋值后，可以从另一个成员“看同一块内存”  
所以可以得出心跳包中的 uint32 custom_mode = (main_mode<<16)|(sub_mode<<24);    

比如定点模式POSCTL对应的custom_mode就是十六进制 00 03 00 00 ，也就是main_mode是3，sub_mode是0 。   


最新PX4代码是这么设置base_mode的  
PX4-Autopilot-main/src/modules/mavlink/streams/HEARTBEAT.hpp
```
			// always send the heartbeat, independent of the update status of the topics
			vehicle_status_s vehicle_status{};
			_vehicle_status_sub.copy(&vehicle_status);

			vehicle_control_mode_s vehicle_control_mode{};
			_vehicle_control_mode_sub.copy(&vehicle_control_mode);

			actuator_armed_s actuator_armed{};
			_acturator_armed_sub.copy(&actuator_armed);

			// uint8_t base_mode (MAV_MODE_FLAG) - System mode bitmap.
			uint8_t base_mode = MAV_MODE_FLAG_CUSTOM_MODE_ENABLED;

			if (vehicle_status.arming_state == vehicle_status_s::ARMING_STATE_ARMED) {
				base_mode |= MAV_MODE_FLAG_SAFETY_ARMED;
			}

			if (vehicle_status.hil_state == vehicle_status_s::HIL_STATE_ON) {
				base_mode |= MAV_MODE_FLAG_HIL_ENABLED;
			}

			if (vehicle_control_mode.flag_control_manual_enabled) {
				base_mode |= MAV_MODE_FLAG_MANUAL_INPUT_ENABLED;
			}

			if (vehicle_control_mode.flag_control_attitude_enabled) {
				base_mode |= MAV_MODE_FLAG_STABILIZE_ENABLED;
			}

			if (vehicle_control_mode.flag_control_auto_enabled) {
				base_mode |= MAV_MODE_FLAG_AUTO_ENABLED | MAV_MODE_FLAG_STABILIZE_ENABLED | MAV_MODE_FLAG_GUIDED_ENABLED;
```


PX4-Autopilot-main/src/modules/commander/ModeUtil/control_mode.cpp
```
void getVehicleControlMode(uint8_t nav_state, uint8_t vehicle_type,
			   const offboard_control_mode_s &offboard_control_mode,
			   vehicle_control_mode_s &vehicle_control_mode)
{

	switch (nav_state) {
	case vehicle_status_s::NAVIGATION_STATE_MANUAL:
		vehicle_control_mode.flag_control_manual_enabled = true;
		vehicle_control_mode.flag_control_attitude_enabled = stabilization_required(vehicle_type);
		vehicle_control_mode.flag_control_rates_enabled = stabilization_required(vehicle_type);
		vehicle_control_mode.flag_control_allocation_enabled = true;
		break;

	case vehicle_status_s::NAVIGATION_STATE_STAB:
		vehicle_control_mode.flag_control_manual_enabled = true;
		vehicle_control_mode.flag_control_attitude_enabled = true;
		vehicle_control_mode.flag_control_rates_enabled = true;
		vehicle_control_mode.flag_control_allocation_enabled = true;
		break;

	case vehicle_status_s::NAVIGATION_STATE_ALTCTL:
	case vehicle_status_s::NAVIGATION_STATE_ALTITUDE_CRUISE:
		vehicle_control_mode.flag_control_manual_enabled = true;
		vehicle_control_mode.flag_control_altitude_enabled = true;
		vehicle_control_mode.flag_control_climb_rate_enabled = true;
		vehicle_control_mode.flag_control_attitude_enabled = true;
		vehicle_control_mode.flag_control_rates_enabled = true;
		vehicle_control_mode.flag_control_allocation_enabled = true;
		break;

	case vehicle_status_s::NAVIGATION_STATE_POSCTL:
	case vehicle_status_s::NAVIGATION_STATE_POSITION_SLOW:
		vehicle_control_mode.flag_control_manual_enabled = true;
		vehicle_control_mode.flag_control_position_enabled = true;
		vehicle_control_mode.flag_control_velocity_enabled = true;
		vehicle_control_mode.flag_control_altitude_enabled = true;
		vehicle_control_mode.flag_control_climb_rate_enabled = true;
		vehicle_control_mode.flag_control_attitude_enabled = true;
		vehicle_control_mode.flag_control_rates_enabled = true;
		vehicle_control_mode.flag_control_allocation_enabled = true;
		break;

	case vehicle_status_s::NAVIGATION_STATE_AUTO_RTL:
	case vehicle_status_s::NAVIGATION_STATE_AUTO_LAND:
	case vehicle_status_s::NAVIGATION_STATE_AUTO_PRECLAND:
	case vehicle_status_s::NAVIGATION_STATE_AUTO_MISSION:
	case vehicle_status_s::NAVIGATION_STATE_AUTO_LOITER:
	case vehicle_status_s::NAVIGATION_STATE_AUTO_TAKEOFF:
	case vehicle_status_s::NAVIGATION_STATE_AUTO_VTOL_TAKEOFF:
		vehicle_control_mode.flag_control_auto_enabled = true;
		vehicle_control_mode.flag_control_position_enabled = true;
		vehicle_control_mode.flag_control_velocity_enabled = true;
		vehicle_control_mode.flag_control_altitude_enabled = true;
		vehicle_control_mode.flag_control_climb_rate_enabled = true;
		vehicle_control_mode.flag_control_attitude_enabled = true;
		vehicle_control_mode.flag_control_rates_enabled = true;
		vehicle_control_mode.flag_control_allocation_enabled = true;
		break;

	case vehicle_status_s::NAVIGATION_STATE_ACRO:
		vehicle_control_mode.flag_control_manual_enabled = true;
		vehicle_control_mode.flag_control_rates_enabled = true;
		vehicle_control_mode.flag_control_allocation_enabled = true;
		break;

	case vehicle_status_s::NAVIGATION_STATE_DESCEND:
		vehicle_control_mode.flag_control_auto_enabled = true;
		vehicle_control_mode.flag_control_climb_rate_enabled = true;
		vehicle_control_mode.flag_control_attitude_enabled = true;
		vehicle_control_mode.flag_control_rates_enabled = true;
		vehicle_control_mode.flag_control_allocation_enabled = true;
		break;

	case vehicle_status_s::NAVIGATION_STATE_TERMINATION:
		/* disable all controllers on termination */
		vehicle_control_mode.flag_control_termination_enabled = true;
		break;

	case vehicle_status_s::NAVIGATION_STATE_OFFBOARD:
		vehicle_control_mode.flag_control_offboard_enabled = true;

		if (offboard_control_mode.position) {
			vehicle_control_mode.flag_control_position_enabled = true;
			vehicle_control_mode.flag_control_velocity_enabled = true;
			vehicle_control_mode.flag_control_altitude_enabled = true;
			vehicle_control_mode.flag_control_climb_rate_enabled = true;
			vehicle_control_mode.flag_control_acceleration_enabled = true;
			vehicle_control_mode.flag_control_attitude_enabled = true;
			vehicle_control_mode.flag_control_rates_enabled = true;
			vehicle_control_mode.flag_control_allocation_enabled = true;

		} else if (offboard_control_mode.velocity) {
			vehicle_control_mode.flag_control_velocity_enabled = true;
			vehicle_control_mode.flag_control_altitude_enabled = true;
			vehicle_control_mode.flag_control_climb_rate_enabled = true;
			vehicle_control_mode.flag_control_acceleration_enabled = true;
			vehicle_control_mode.flag_control_attitude_enabled = true;
			vehicle_control_mode.flag_control_rates_enabled = true;
			vehicle_control_mode.flag_control_allocation_enabled = true;

		} else if (offboard_control_mode.acceleration) {
			vehicle_control_mode.flag_control_acceleration_enabled = true;
			vehicle_control_mode.flag_control_attitude_enabled = true;
			vehicle_control_mode.flag_control_rates_enabled = true;
			vehicle_control_mode.flag_control_allocation_enabled = true;

		} else if (offboard_control_mode.attitude) {
			vehicle_control_mode.flag_control_attitude_enabled = true;
			vehicle_control_mode.flag_control_rates_enabled = true;
			vehicle_control_mode.flag_control_allocation_enabled = true;

		} else if (offboard_control_mode.body_rate) {
			vehicle_control_mode.flag_control_rates_enabled = true;
			vehicle_control_mode.flag_control_allocation_enabled = true;

		} else if (offboard_control_mode.thrust_and_torque) {
			vehicle_control_mode.flag_control_allocation_enabled = true;
		}

		break;

	case vehicle_status_s::NAVIGATION_STATE_AUTO_FOLLOW_TARGET:

	// Follow Target supports RC adjustment, so disable auto control mode to disable
	// the Flight Task from exiting itself when RC stick movement is detected.
	case vehicle_status_s::NAVIGATION_STATE_ORBIT:
		vehicle_control_mode.flag_control_manual_enabled = false;
		vehicle_control_mode.flag_control_auto_enabled = false;
		vehicle_control_mode.flag_control_position_enabled = true;
		vehicle_control_mode.flag_control_velocity_enabled = true;
		vehicle_control_mode.flag_control_altitude_enabled = true;
		vehicle_control_mode.flag_control_climb_rate_enabled = true;
		vehicle_control_mode.flag_control_attitude_enabled = true;
		vehicle_control_mode.flag_control_rates_enabled = true;
		vehicle_control_mode.flag_control_allocation_enabled = true;
		break;

	// vehicle_status_s::NAVIGATION_STATE_EXTERNALx: handled in ModeManagement
	default:
		break;
	}

}
```

 **HEARTBEAT.hpp里面给出了MAV_MODE_FLAG_MANUAL_INPUT_ENABLED， MAV_MODE_FLAG_STABILIZE_ENABLED， MAV_MODE_FLAG_AUTO_ENABLED， MAV_MODE_FLAG_GUIDED_ENABLED和vehicle_control_mode.flag_control_manual_enabled，vehicle_control_mode.flag_control_attitude_enabled，vehicle_control_mode.flag_control_auto_enabled的对应关系。
control_mode.cpp的getVehicleControlMode函数里给出了PX4各个custom_mode和vehicle_control_mode.flag_control_manual_enabled，vehicle_control_mode.flag_control_attitude_enabled，vehicle_control_mode.flag_control_auto_enabled的对应关系，这样就可以得到PX4各个custom_mode和MAV_MODE_FLAG_MANUAL_INPUT_ENABLED， MAV_MODE_FLAG_STABILIZE_ENABLED， MAV_MODE_FLAG_AUTO_ENABLED， MAV_MODE_FLAG_GUIDED_ENABLED的对应关系。** 整理为如下。  


由上面可以整理出，PX4的每种custom_mode和base_mode中的MAV_MODE_FLAG_MANUAL_INPUT_ENABLED，MAV_MODE_FLAG_GUIDED_ENABLED，MAV_MODE_FLAG_AUTO_ENABLED这三个标志位的对应关系(不同PX4版本可能有微小差异，因为代码在更新)  
| 模式 | manual | guide | auto |
|---|---:|---:|---:|
| `MANUAL` | 1 | 0 | 0 |
| `STABILIZED` | 1 | 0 | 0 |
| `ACRO` | 1 | 0 | 0 |
| `ALTCTL` | 1 | 0 | 0 |
| `ALTITUDE_CRUISE` | 1 | 0 | 0 |
| `POSCTL` | 1 | 0 | 0 |
| `POSITION_SLOW` | 1 | 0 | 0 |
| `OFFBOARD` | 0 | 0 | 0 |
| `AUTO.MISSION` | 0 | 1 | 1 |
| `AUTO.LOITER` | 0 | 1 | 1 |
| `AUTO.RTL` | 0 | 1 | 1 |
| `AUTO.LAND` | 0 | 1 | 1 |
| `AUTO.PRECLAND` | 0 | 1 | 1 |
| `AUTO.TAKEOFF` | 0 | 1 | 1 |
| `AUTO.VTOL_TAKEOFF` | 0 | 1 | 1 |
| `DESCEND` | 0 | 1 | 1 |
| `AUTO.FOLLOW_TARGET` | 0 | 0 | 0 |
| `ORBIT` | 0 | 0 | 0 |
| `TERMINATION` | 0 | 0 | 0 |

里面有个规律是 guide 与 auto 总是同时为 1 或同时为 0 。

/mavros/state话题里的guided和manual_input便是与base_mode中的MAV_MODE_FLAG_MANUAL_INPUT_ENABLED和MAV_MODE_FLAG_GUIDED_ENABLED相对应，为什么/mavros/state话题里没有auto选项了，可能由上表可以看出custom_mode的guide 与 auto 总是同时为 1 或同时为 0，再列一个auto选项可能意义不大。    
https://github.com/mavlink/mavros/mavros/src/plugins/sys_status.cpp  

```
    // build state message after updating uas
    auto state_msg = mavros_msgs::msg::State();
    state_msg.header.stamp = stamp;
    state_msg.connected = true;
    state_msg.armed = !!(hb.base_mode & enum_value(MAV_MODE_FLAG::SAFETY_ARMED));
    state_msg.guided = !!(hb.base_mode & enum_value(MAV_MODE_FLAG::GUIDED_ENABLED));
    state_msg.manual_input = !!(hb.base_mode & enum_value(MAV_MODE_FLAG::MANUAL_INPUT_ENABLED));
    state_msg.mode = vehicle_mode;
    state_msg.system_status = hb.system_status;

    state_pub->publish(state_msg);

```
实飞PX4无人机时，可以看到/mavros/state话题中的mode和guided与manual_input的对应关系符合上面整理出的custom_mode和base_mode中的MAV_MODE_FLAG_MANUAL_INPUT_ENABLED，MAV_MODE_FLAG_GUIDED_ENABLED，MAV_MODE_FLAG_AUTO_ENABLED这三个标志位的对应关系表格。  
![输入图片说明](picture/2026-04-20%2021-38-45%E5%B1%8F%E5%B9%95%E6%88%AA%E5%9B%BE.png)  
![输入图片说明](picture/2026-04-20%2021-39-03%E5%B1%8F%E5%B9%95%E6%88%AA%E5%9B%BE.png)

对于STABILIZE_ENABLED标志位  
```cpp
if (vehicle_control_mode.flag_control_attitude_enabled) {
    base_mode |= MAV_MODE_FLAG_STABILIZE_ENABLED;
}

if (vehicle_control_mode.flag_control_auto_enabled) {
    base_mode |= MAV_MODE_FLAG_AUTO_ENABLED
              | MAV_MODE_FLAG_STABILIZE_ENABLED
              | MAV_MODE_FLAG_GUIDED_ENABLED;
}
```

可以得到：

```text
STABILIZE_ENABLED = flag_control_attitude_enabled || flag_control_auto_enabled
```
它的意思就是拥有flag_control_attitude_enabled标志位置1和flag_control_auto_enabled标志位置1的custom_mode，它对应的base_mode的STABILIZE_ENABLED标志位也需要置1。  
这样结合getVehicleControlMode函数，就可以得到

PX4中各个custom_mode和base_mode中的 `STABILIZE_ENABLED`标志位对应关系 

| custom_mode | STABILIZE_ENABLED |
|---|---:|
| `MANUAL` | 条件值 |
| `STABILIZED` | 1 |
| `ACRO` | 0 |
| `ALTCTL` | 1 |
| `ALTITUDE_CRUISE` | 1 |
| `POSCTL` | 1 |
| `POSITION_SLOW` | 1 |
| `OFFBOARD` | 条件值 |
| `AUTO.MISSION` | 1 |
| `AUTO.LOITER` | 1 |
| `AUTO.RTL` | 1 |
| `AUTO.LAND` | 1 |
| `AUTO.PRECLAND` | 1 |
| `AUTO.TAKEOFF` | 1 |
| `AUTO.VTOL_TAKEOFF` | 1 |
| `DESCEND` | 1 |
| `AUTO.FOLLOW_TARGET` | 1 |
| `ORBIT` | 1 |
| `TERMINATION` | 0 |



两个“条件值”模式说明

1. `MANUAL`
源码里是：

```cpp
vehicle_control_mode.flag_control_attitude_enabled = stabilization_required(vehicle_type);
```

所以：

- 若 `stabilization_required(vehicle_type) == true`，则 `STABILIZE_ENABLED = 1`
- 若 `stabilization_required(vehicle_type) == false`，则 `STABILIZE_ENABLED = 0`

也就是说：

| custom_mode | STABILIZE_ENABLED |
|---|---:|
| `MANUAL` | `stabilization_required(vehicle_type)` |


2. `OFFBOARD`
源码里 `OFFBOARD` 要看 `offboard_control_mode` 的具体类型：

| OFFBOARD 控制类型 | STABILIZE_ENABLED |
|---|---:|
| `position` | 1 |
| `velocity` | 1 |
| `acceleration` | 1 |
| `attitude` | 1 |
| `body_rate` | 0 |
| `thrust_and_torque` | 0 |

因此：

| custom_mode | STABILIZE_ENABLED |
|---|---:|
| `OFFBOARD` | 取决于 `offboard_control_mode` |



下表是完整的vehicle_control_mode，上面所用到的vehicle_control_mode.flag_control_manual_enabled，vehicle_control_mode.flag_control_attitude_enabled，vehicle_control_mode.flag_control_auto_enabled来自于此。  
https://docs.px4.io/main/en/msg_docs/VehicleControlMode  
![输入图片说明](picture/2026-04-15%2023-03-15%E5%B1%8F%E5%B9%95%E6%88%AA%E5%9B%BE.png)

总结一下，对于base_mode的8项，其实确定了custom_mode，MAV_MODE_FLAG_AUTO_ENABLED，MAV_MODE_FLAG_GUIDED_ENABLED，MAV_MODE_FLAG_STABILIZE_ENABLED，MAV_MODE_FLAG_MANUAL_INPUT_ENABLED，这四项就可以自动确定好了，	MAV_MODE_FLAG_CUSTOM_MODE_ENABLED默认为1，MAV_MODE_FLAG_TEST_ENABLED默认为0，就MAV_MODE_FLAG_HIL_ENABLED和MAV_MODE_FLAG_SAFETY_ARMED会可能根据实际情况改变，它们这个意思就非常清晰明确了，如果是硬件在环仿真，MAV_MODE_FLAG_HIL_ENABLED就置为1，否则为0，MAV_MODE_FLAG_SAFETY_ARMED则是如果解锁了则置为1否则为0。 这样我们就弄清楚了base_mode的8个bit位是如何赋值的了。   

##### system_status  

    含义：系统状态。
    作用：描述当前飞机的健康和生命周期状态。

![输入图片说明](picture/2026-04-15%2009-01-31%E5%B1%8F%E5%B9%95%E6%88%AA%E5%9B%BE.png)
    常见取值：
        0: MAV_STATE_UNINIT (未初始化)
        3: MAV_STATE_STANDBY (待机，准备解锁)
        4: MAV_STATE_ACTIVE (处于活动状态，如飞行中)
        5: MAV_STATE_CRITICAL (出现严重故障)
        6: MAV_STATE_EMERGENCY (紧急状态，迫降中)

##### mavlink_version  
MAVLink 次版本号      
https://mavlink.io/zh/guide/mavlink_version.html  
HEARTBEAT.mavlink_version field contains the minor version number. This is the <version> field defined in the Message Definitions (version in common.xml for dialects that depend on the common message set).  
![输入图片说明](picture/Screenshot%202026-04-15%20at%2010-04-22%20MAVLink%20%E7%89%88%E6%9C%AC%20MAVLink%20Guide.png)
主版本和次版本的区别：
主版本号 (MAVLink 1 或 MAVLink 2)：就像书的第一版和第二版。  
次版本号 (如 3)：就像书在同一版内的第3次印刷或修订。从当前消息定义文件 common.xml 来看，无论是基于 MAVLink 1 还是 MAVLink 2 协议传输的数据包，其心跳消息中 mavlink_version 字段的当前值都是 3。  

mavlink_version这个字段不是我们手动赋值的。心跳包的打包函数mavlink_msg_heartbeat_pack里面也没有它的位置，而且在打包函数代码里可以看到mavlink_version自动赋值为3了。   
mavlink/include/minimal/mavlink_msg_heartbeat.h
```
/**
 * @brief Pack a heartbeat message
 * @param system_id ID of this system
 * @param component_id ID of this component (e.g. 200 for IMU)
 * @param msg The MAVLink message to compress the data into
 *
 * @param type  Vehicle or component type. For a flight controller component the vehicle type (quadrotor, helicopter, etc.). For other components the component type (e.g. camera, gimbal, etc.). This should be used in preference to component id for identifying the component type.
 * @param autopilot  Autopilot type / class. Use MAV_AUTOPILOT_INVALID for components that are not flight controllers.
 * @param base_mode  System mode bitmap.
 * @param custom_mode  A bitfield for use for autopilot-specific flags
 * @param system_status  System status flag.
 * @return length of the message in bytes (excluding serial stream start sign)
 */
static inline uint16_t mavlink_msg_heartbeat_pack(uint8_t system_id, uint8_t component_id, mavlink_message_t* msg,
                               uint8_t type, uint8_t autopilot, uint8_t base_mode, uint32_t custom_mode, uint8_t system_status)
{
#if MAVLINK_NEED_BYTE_SWAP || !MAVLINK_ALIGNED_FIELDS
    char buf[MAVLINK_MSG_ID_HEARTBEAT_LEN];
    _mav_put_uint32_t(buf, 0, custom_mode);
    _mav_put_uint8_t(buf, 4, type);
    _mav_put_uint8_t(buf, 5, autopilot);
    _mav_put_uint8_t(buf, 6, base_mode);
    _mav_put_uint8_t(buf, 7, system_status);
    _mav_put_uint8_t(buf, 8, 3);

        memcpy(_MAV_PAYLOAD_NON_CONST(msg), buf, MAVLINK_MSG_ID_HEARTBEAT_LEN);
#else
    mavlink_heartbeat_t packet;
    packet.custom_mode = custom_mode;
    packet.type = type;
    packet.autopilot = autopilot;
    packet.base_mode = base_mode;
    packet.system_status = system_status;
    packet.mavlink_version = 3;

        memcpy(_MAV_PAYLOAD_NON_CONST(msg), &packet, MAVLINK_MSG_ID_HEARTBEAT_LEN);
#endif

    msg->msgid = MAVLINK_MSG_ID_HEARTBEAT;
    return mavlink_finalize_message(msg, system_id, component_id, MAVLINK_MSG_ID_HEARTBEAT_MIN_LEN, MAVLINK_MSG_ID_HEARTBEAT_LEN, MAVLINK_MSG_ID_HEARTBEAT_CRC);
}
```




#### 2.3.2 和QGC进行心跳包通信
在自己代码里包含上刚刚生成的/mavlink/include/common/mavlink.h，就可以使用mavlink库了，前面介绍过mavlink.h了，在使用common.xml消息集生成的mavlink库时，/mavlink/include/common/mavlink.h就是这个mavlink库的统一入口头文件，使用此mavlink库里面所有的函数及类型只需要包含一个mavlink/include/common/mavlink.h就可以了。  
下面是一个可以和QGC进行mavlink 心跳包收发的程序  
首先说一下原理，mav_qgc_demo.cpp会先模仿飞控往QGC发送心跳包，QGC收到mav_qgc_demo.cpp发来的心跳包之后，QGC作为独立的 MAVLink 节点，会周期性地给“飞控”也就是mav_qgc_demo.cpp发送自己的心跳包。  
此例子的通信是基于UDP的，但是mavlink消息的打包和解析方法与使用串口时是相同的，只是发送和接收整型数组时一个用的UDP的接口一个用串口的接口。  

我们模拟一个处于定点模式的未解锁的四旋翼无人机PX4飞控给QGC发送心跳包
心跳包中各项赋值如下    
飞行器类型我们选择四旋翼MAV_TYPE_QUADROTOR，值是2，飞控固件是PX4我们所以选择MAV_AUTOPILOT_PX4，值是12，
base_mode的值81的二进制是0b01010001，对照MAV_MODE_FLAG表里的定义，其表示没有解锁，遥控器输入已启用，姿态稳定模式已启用，自定义模式已启用。
custom_mode的值为196608，十六进制是 00 03 00 00 ，也就是main_mode是3，sub_mode是0，表示无人机目前处于POSCTL模式也就是定点模式。    
system_status的值是3: MAV_STATE_STANDBY (待机，准备解锁)  
```
        // 打包 HEARTBEAT
        mavlink_msg_heartbeat_pack(
            1,                // 本机 system id
            MAV_COMP_ID_AUTOPILOT1,             // 本机 component id
            &msg,
            MAV_TYPE_QUADROTOR,       // 飞行器类型
            MAV_AUTOPILOT_PX4,    // 自动驾驶仪类型
            0b01010001,                        // base_mode
            0x00030000,                        // custom_mode
            MAV_STATE_STANDBY          // 系统状态
        );
```
mavlink_msg_heartbeat_pack函数最开头两个参数system id和component id也坐下说明  
System ID (系统 ID)
*   **定义**：用于区分物理上的不同“载具”或“实体”。
*   **含义**：每一个独立的无人机、地面站、天线追踪器等都被视为一个完整的系统。
*   **取值范围**：`uint8_t` (0-255)。
*   **应用场景**：
    *   如果你同时控制三架无人机，你需要将它们的 System ID 分别设置为 1, 2, 3。
    *   当消息在链路上广播时，接收方根据 `sysid` 来判断这封信是谁发出来的。

Component ID (组件 ID)
*   **定义**：用于区分同一套系统内部的不同“功能模块”或“硬件单元”。
*   **含义**：一个系统中可以包含多个运行 MAVLink 的组件。
*   **取值范围**：`uint8_t` (0-255)。根据 MAVLink 标准，某些 ID 是预留给特定功能的：
    *   **1**：`MAV_COMP_ID_AUTOPILOT1`（飞控核心，通常默认值）。
    *   **154**：`MAV_COMP_ID_GIMBAL`（云台/吊舱）。
    *   **191**：`MAV_COMP_ID_ONBOARD_COMPUTER`（机载配套电脑，如树莓派/Jetson）。
*   **应用场景**：
    *   在一架无人机（sysid=1）上，飞控发送的状态包 `compid` 为 1，而云台发送的角度包 `compid` 为 154。地面站可以接收到来自同一台飞机的不同模块的信息。



这里面包含了mavlink消息的打包两步走，和mavlink的消息解析两步走，以最基础的mavlink消息心跳包为例。 

打包两步走  
```
        mavlink_message_t msg;
        uint8_t send_buf[MAVLINK_MAX_PACKET_LEN];

        // 打包 HEARTBEAT
        mavlink_msg_heartbeat_pack(
            1,                // 本机 system id
            MAV_COMP_ID_AUTOPILOT1,             // 本机 component id
            &msg,
            MAV_TYPE_QUADROTOR,       // 飞行器类型，可自行改
            MAV_AUTOPILOT_PX4,    // 自动驾驶仪类型
            0b01010001,                        // base_mode
            0x00030000,                        // custom_mode
            MAV_STATE_STANDBY          // 系统状态
        );

        // 转为字节流
        uint16_t len = mavlink_msg_to_send_buffer(send_buf, &msg);
```
发送
```
        // 发送给 QGC
        sendto(sock, send_buf, len, 0, (sockaddr*)&qgc, sizeof(qgc));
```

接收
```
        int n = recvfrom(sock, recv_buf, sizeof(recv_buf), 0, (sockaddr*)&src, &slen);
```

解析两步走  
```
mavlink_parse_char(MAVLINK_COMM_0, recv_buf[i], &rmsg, &status)
                        mavlink_msg_heartbeat_decode(&msg, &hb);
```


mav_qgc_demo.cpp
```
#include <iostream>
#include <unistd.h>
#include <arpa/inet.h>
#include <sys/socket.h>
#include <fcntl.h>

#include "../mavlink/include/common/mavlink.h"

int main() {
    // 1. 创建UDP socket
    int sock = socket(AF_INET, SOCK_DGRAM, 0);

    // 2. 绑定本地端口，用来接收QGC回包
    sockaddr_in local{};
    local.sin_family = AF_INET;
    local.sin_port = htons(14551);
    local.sin_addr.s_addr = INADDR_ANY;
    bind(sock, (sockaddr*)&local, sizeof(local));

    // 3. 设置QGC地址（本机运行QGC时通常是127.0.0.1:14550）
    sockaddr_in qgc{};
    qgc.sin_family = AF_INET;
    qgc.sin_port = htons(14550);
    inet_pton(AF_INET, "192.168.1.10", &qgc.sin_addr);

    // 4. 设置非阻塞，避免recvfrom卡住程序
    fcntl(sock, F_SETFL, O_NONBLOCK);

    std::cout << "Start send heartbeat to QGC...\n";

    while (true) {
        // ===== 发送一个HEARTBEAT =====
        mavlink_message_t msg;
        uint8_t send_buf[MAVLINK_MAX_PACKET_LEN];

        // 打包 HEARTBEAT
        mavlink_msg_heartbeat_pack(
            1,                // 本机 system id
            MAV_COMP_ID_AUTOPILOT1,             // 本机 component id
            &msg,
            MAV_TYPE_QUADROTOR,       // 飞行器类型，可自行改
            MAV_AUTOPILOT_PX4,    // 自动驾驶仪类型
            0b01010001,                        // base_mode
            0x00030000,                        // custom_mode
            MAV_STATE_STANDBY          // 系统状态
        );


        // 转为字节流
        uint16_t len = mavlink_msg_to_send_buffer(send_buf, &msg);
        // 发送给 QGC
        sendto(sock, send_buf, len, 0, (sockaddr*)&qgc, sizeof(qgc));
        std::cout << "       Send HEARTBEAT to QGC\n";

        // ===== 尝试接收QGC返回的数据 =====
        uint8_t recv_buf[1024];
        sockaddr_in src{};
        socklen_t slen = sizeof(src);
        int n = recvfrom(sock, recv_buf, sizeof(recv_buf), 0, (sockaddr*)&src, &slen);

        if (n > 0) {
            mavlink_message_t rmsg;
            mavlink_status_t status;

            for (int i = 0; i < n; i++) {
                if (mavlink_parse_char(MAVLINK_COMM_0, recv_buf[i], &rmsg, &status)) {
                    if (rmsg.msgid == MAVLINK_MSG_ID_HEARTBEAT) {
                        mavlink_heartbeat_t hb;
                        mavlink_msg_heartbeat_decode(&rmsg, &hb);

                        std::cout << "====== HEARTBEAT from QGC ======" << std::endl;
                        std::cout << "sysid         : " << static_cast<int>(msg.sysid) << std::endl;
                        std::cout << "compid        : " << static_cast<int>(msg.compid) << std::endl;
                        std::cout << "type          : " << static_cast<int>(hb.type) << std::endl;
                        std::cout << "autopilot     : " << static_cast<int>(hb.autopilot) << std::endl;
                        std::cout << "base_mode     : " << static_cast<int>(hb.base_mode) << std::endl;
                        std::cout << "custom_mode   : " << hb.custom_mode << std::endl;
                        std::cout << "system_status : " << static_cast<int>(hb.system_status) << std::endl;
                        std::cout << "mavlink_ver   : " << static_cast<int>(hb.mavlink_version) << std::endl;
                        std::cout << "=====================================" << std::endl;
                    }
                }
            }
        }

        sleep(1); // 每1秒发一次
    }

    close(sock);
    return 0;
}
```

代码中#include "../mavlink/include/common/mavlink.h"的mavlink.h改为实际路径  
代码中的inet_pton(AF_INET, "192.168.1.10", &qgc.sin_addr);里面的IP地址需要改为QGC所在的主机的实际的局域网IP地址。  

编译命令  

```
g++ mav_qgc_demo.cpp  -o mav_qgc_demo
```
运行命令

```
./mav_qgc_demo
```
QGC在没有收到心跳包的时候，右上角是显示为Disconnect的。 
![输入图片说明](picture/%E5%B1%8F%E5%B9%95%E6%88%AA%E5%9B%BE%202026-04-15%20073219.png)
运行mav_qgc_demo发送心跳包后可以看到右上角的Disconnect不见了，表示QGC显示连接上了“飞控”，并显示了“飞控”当前模式以及是否解锁，显示的是未解锁，并且是定点模式，这和我们发的心跳包里的base_mode和custom_mode的信息一致，QGC MAVLink Inspector显示接收到了mav_qgc_demo发来的mavlink心跳包，mav_qgc_demo终端也显示接收到了QGC发来的mavlink心跳包。    
![输入图片说明](picture/%E5%B1%8F%E5%B9%95%E6%88%AA%E5%9B%BE%202026-04-15%20112317.png)  
![输入图片说明](picture/%E5%B1%8F%E5%B9%95%E6%88%AA%E5%9B%BE%202026-04-15%20112419.png)  

我们可以同时来分析一下地面站返回的心跳包，type是6对应的MAV_TYPE_GCS，正好是地面站，autopilot是8对应的MAV_AUTOPILOT_INVALID，没有有效的自动驾驶仪，例如地面站或其他 MAVLink 组件 ，和注释一致。对于base_mode值为192，base_mode的192 = 128 + 64，按 MAV_MODE_FLAG 拆开是：128 = MAV_MODE_FLAG_SAFETY_ARMED和64 = MAV_MODE_FLAG_MANUAL_INPUT_ENABLED，原意是已经解锁且可以手动操控，这个和实际不相符，至少不是我们发给QGC的心跳包的状态值，这是因为QGC内部发心跳包的时候，base_mode和custom_mode这两项是给的固定值，base_mode给的MAV_MODE_MANUAL_ARMED即192，custom_mode给的0，具体代码在MultiVehicleManager::_sendGCSHeartbeat()函数里，可能对于地面站而言，base_mode和custom_mode没有实际太多意义，system_status是4对应MAV_STATE_ACTIVE，这个QGC内部也是直接给的固定值MAV_STATE_ACTIVE，飞控拿到QGC的心跳包，也不会去读取其base_mode，custom_mode和system_status，因为飞控的模式和状态飞控自己就知道，所以QGC的心跳包的base_mode，custom_mode和system_status值是多少没有影响，mavlink_version为3这个是默认的，这个次版本目前一般都是3。  

地面站返回的心跳包各项数值  
```
system_id        : 1
component_id     : 1
type        : 6
autopilot   : 8
base_mode   : 192
custom_mode : 0
system_status : 4
mavlink_version : 3
```

QGC中发送心跳包的代码，QGC代码中搜MAV_TYPE_GCS可以搜到   
qgroundcontrol/src/Vehicle/MultiVehicleManager.cc
```
void MultiVehicleManager::_sendGCSHeartbeat()
{
    if (!SettingsManager::instance()->mavlinkSettings()->sendGCSHeartbeat()->rawValue().toBool()) {
        return;
    }

    const QList<SharedLinkInterfacePtr> sharedLinks = LinkManager::instance()->links();
    for (const SharedLinkInterfacePtr &link: sharedLinks) {
        if (!link->isConnected()) {
            continue;
        }

        const SharedLinkConfigurationPtr linkConfiguration = link->linkConfiguration();
        if (linkConfiguration->isHighLatency()) {
            continue;
        }

        mavlink_message_t message{};
        (void) mavlink_msg_heartbeat_pack_chan(
            MAVLinkProtocol::instance()->getSystemId(),
            MAVLinkProtocol::instance()->getComponentId(),
            link->mavlinkChannel(),
            &message,
            MAV_TYPE_GCS,
            MAV_AUTOPILOT_INVALID,
            MAV_MODE_MANUAL_ARMED,
            0,
            MAV_STATE_ACTIVE
        );

        uint8_t buffer[MAVLINK_MAX_PACKET_LEN];
        const uint16_t len = mavlink_msg_to_send_buffer(buffer, &message);
        (void) link->writeBytesThreadSafe(reinterpret_cast<const char*>(buffer), len);
    }
}
```
MAV_MODE_MANUAL_ARMED的值是192，MAV_MODE这个枚举目前似乎已经弃用了，改用MAV_MODE_FLAG这个枚举，但目前最新的QGC代码里确实还是用的MAV_MODE的枚举成员MAV_MODE_MANUAL_ARMED。  
https://mavlink.io/zh/messages/common.html  
![输入图片说明](picture/2026-04-16%2015-50-16%E5%B1%8F%E5%B9%95%E6%88%AA%E5%9B%BE.png)
mavlink/include/common/common.h  
```
typedef enum MAV_MODE
{
   MAV_MODE_PREFLIGHT=0, /* System is not ready to fly, booting, calibrating, etc. No flag is set. | */
   MAV_MODE_MANUAL_DISARMED=64, /* System is allowed to be active, under manual (RC) control, no stabilization | */
   MAV_MODE_TEST_DISARMED=66, /* UNDEFINED mode. This solely depends on the autopilot - use with caution, intended for developers only. | */
   MAV_MODE_STABILIZE_DISARMED=80, /* System is allowed to be active, under assisted RC control. | */
   MAV_MODE_GUIDED_DISARMED=88, /* System is allowed to be active, under autonomous control, manual setpoint | */
   MAV_MODE_AUTO_DISARMED=92, /* System is allowed to be active, under autonomous control and navigation (the trajectory is decided onboard and not pre-programmed by waypoints) | */
   MAV_MODE_MANUAL_ARMED=192, /* System is allowed to be active, under manual (RC) control, no stabilization | */
   MAV_MODE_TEST_ARMED=194, /* UNDEFINED mode. This solely depends on the autopilot - use with caution, intended for developers only. | */
   MAV_MODE_STABILIZE_ARMED=208, /* System is allowed to be active, under assisted RC control. | */
   MAV_MODE_GUIDED_ARMED=216, /* System is allowed to be active, under autonomous control, manual setpoint | */
   MAV_MODE_AUTO_ARMED=220, /* System is allowed to be active, under autonomous control and navigation (the trajectory is decided onboard and not pre-programmed by waypoints) | */
   MAV_MODE_ENUM_END=221, /*  | */
} MAV_MODE;
#endif
```


和QGC通信时 UDP编程所需要注意的点:   
如果程序对**同一个 UDP socket**先 `bind` 了本地端口，再用它 `sendto`，那么：

- **监听端口是这个本地端口**
- **发送源端口也是这个本地端口**  

如果不主动 bind，直接 sendto()，那么操作系统会自动给这个 socket 分配一个临时端口（ephemeral port），发送源端口 = 系统自动分配的临时端口，虽然可以继续用这个 socket 接收回包，但不知道这个端口是多少，除非调用 getsockname() 去查，所以对于和QGC的通信，需要用固定端口发 heartbeat，也从固定端口接收 QGC 返回的数据，就需要bind。  

## 3 mavlink解析函数  

### 3.1 mavlink消息的打包发送
讲mavlink的解析函数前，可以先简单看一下mavlink消息的打包，mavlink消息的打包比较简单，可以叫两步走或者三步走，第一步先通过mavlink_msg_xxx_pack函数打包出一个mavlink_message_t类型，这个过程完成payload部分的赋值，第二步把这个mavlink_message_t类型转为真正给串口或者UDP发送的整型数组，也就是mavlink_msg_to_send_buffer函数，第三步就是调用串口或者UDP发送函数把这个整型数组发送出去了。

打包两步走是依次用这两个函数:  
1. mavlink_msg_xxx_pack 	组包接口，按照协议封装数据，以mavlink_message_t结构对外提供，默认使用通道MAVLINK_COMM_0，这个函数在对应消息的头文件mavlink_msg_xxx.h里。如果要指定通道，可以用mavlink_msg_xxx_pack_chan，同mavlink_msg_xxx_pack，但可以指定通道，这个函数也在对应消息的头文件mavlink_msg_xxx.h里。     
```
mavlink_msg_xxx_pack()
    ├─ 把 field1/field2/... 写入 payload
    ├─ 设置 msg->msgid
    └─ mavlink_finalize_message()
         ├─ 填 header
         ├─ 分配/递增 seq
         ├─ 计算 CRC + crc_extra
         └─ 返回帧长度
```
mavlink_finalize_message()函数的作用是把一个“已经填好消息 ID 和 payload 的 mavlink_message_t”，补全成一个可以直接发送的 MAVLink 数据包，更准确地说是把已填好消息 ID 和 payload 的 mavlink_message_t，补齐头字段、序列号和校验信息，形成一个完整的 MAVLink 消息对象，mavlink_finalize_message()函数是在mavlink_helpers.h里面定义的。  
2. mavlink_msg_to_send_bufffer 	将mavlink_message_t结构体转换为buf，这个函数在mavlink_helpers.h里。    




一些使用示例如下   

```
/*Send Heartbeat */
/**
 * @brief Pack a heartbeat message
 * @param system_id ID of this system
 * @param component_id ID of this component (e.g. 200 for IMU)
 * @param msg The MAVLink message to compress the data into
 *
 * @param type  Vehicle or component type. For a flight controller component the vehicle type (quadrotor, helicopter, etc.). For other components the component type (e.g. camera, gimbal, etc.). This should be used in preference to component id for identifying the component type.
 * @param autopilot  Autopilot type / class. Use MAV_AUTOPILOT_INVALID for components that are not flight controllers.
 * @param base_mode  System mode bitmap.
 * @param custom_mode  A bitfield for use for autopilot-specific flags
 * @param system_status  System status flag.
 * @return length of the message in bytes (excluding serial stream start sign)

static inline uint16_t mavlink_msg_heartbeat_pack(uint8_t system_id, uint8_t component_id, mavlink_message_t* msg,
                               uint8_t type, uint8_t autopilot, uint8_t base_mode, uint32_t custom_mode, uint8_t system_status)
 */
mavlink_msg_heartbeat_pack(1, 200, &msg, MAV_TYPE_HELICOPTER, MAV_AUTOPILOT_GENERIC, MAV_MODE_GUIDED_ARMED, 0, MAV_STATE_ACTIVE);
len = mavlink_msg_to_send_buffer(buf, &msg);
bytes_sent = sendto(sock, buf, len, 0, (struct sockaddr*)&gcAddr, sizeof(struct sockaddr_in));

/* Send Local Position */
/**
 * @brief Pack a local_position_ned message
 * @param system_id ID of this system
 * @param component_id ID of this component (e.g. 200 for IMU)
 * @param msg The MAVLink message to compress the data into
 *
 * @param time_boot_ms [ms] Timestamp (time since system boot).
 * @param x [m] X Position
 * @param y [m] Y Position
 * @param z [m] Z Position
 * @param vx [m/s] X Speed
 * @param vy [m/s] Y Speed
 * @param vz [m/s] Z Speed
 * @return length of the message in bytes (excluding serial stream start sign)

static inline uint16_t mavlink_msg_local_position_ned_pack(uint8_t system_id, uint8_t component_id, mavlink_message_t* msg,
                               uint32_t time_boot_ms, float x, float y, float z, float vx, float vy, float vz)
 */
//boot_ms是开机以来的毫秒数，注意不是微秒  
mavlink_msg_local_position_ned_pack(1, 200, &msg, boot_ms, 
                                position[0], position[1], position[2],
                                position[3], position[4], position[5]);
len = mavlink_msg_to_send_buffer(buf, &msg);
bytes_sent = sendto(sock, buf, len, 0, (struct sockaddr*)&gcAddr, sizeof(struct sockaddr_in));

/* Send attitude */
/**
 * @brief Pack a attitude message
 * @param system_id ID of this system
 * @param component_id ID of this component (e.g. 200 for IMU)
 * @param msg The MAVLink message to compress the data into
 *
 * @param time_boot_ms [ms] Timestamp (time since system boot).
 * @param roll [rad] Roll angle (-pi..+pi)
 * @param pitch [rad] Pitch angle (-pi..+pi)
 * @param yaw [rad] Yaw angle (-pi..+pi)
 * @param rollspeed [rad/s] Roll angular speed
 * @param pitchspeed [rad/s] Pitch angular speed
 * @param yawspeed [rad/s] Yaw angular speed
 * @return length of the message in bytes (excluding serial stream start sign)

static inline uint16_t mavlink_msg_attitude_pack(uint8_t system_id, uint8_t component_id, mavlink_message_t* msg,
                               uint32_t time_boot_ms, float roll, float pitch, float yaw, float rollspeed, float pitchspeed, float yawspeed)
 */  
mavlink_msg_attitude_pack(1, 200, &msg, boot_ms, 1.2, 1.7, 3.14, 0.01, 0.02, 0.03);
len = mavlink_msg_to_send_buffer(buf, &msg);
bytes_sent = sendto(sock, buf, len, 0, (struct sockaddr*)&gcAddr, sizeof(struct sockaddr_in));

```


### 3.2 mavlink解析步骤 

这个解析是分为两步走  
在mavlink官方文档中也有讲解 https://mavlink.io/zh/mavgen_c/  

MAVLink 的接收/解码分为两个阶段：

1. 将输入的数据流解析为表示每个数据包的对象（`mavlink_message_t`）。
2. 将数据包负载(payload部分)中的 MAVLink 消息进一步解码为一个 C 结构体（其字段与原始 XML 定义中的字段相对应）。

下面详细说明这两个步骤。

说明一下下面代码是以common消息集为例的，所以mavlink头文件路径是#include <mavlink/common/mavlink.h>  

#### 3.2.1 第一步 解析数据包（Parsing Packets）

`mavlink_parse_char(...)` 这个函数（定义在 `mavlink_helpers.h` 中）用于解析接收到的 MAVLink 数据。

该函数每次解析 **一个字节**。在解析过程中，它会返回：

- `0`（`MAVLINK_FRAMING_INCOMPLETE`）：表示数据包尚未完整解析完成
- `1`（`MAVLINK_FRAMING_OK`）：表示已经成功解码出一个完整的数据包

参数 `r_mavlink_status` 会在解码过程中持续更新通道状态和错误信息。你可以检查：

- `mavlink_status_t.msg_received`：获取当前字节的解码状态/错误
- `mavlink_status_t.parse_state`：获取当前的解析状态

如果一个数据包被成功解码，那么参数 `r_message` 会被填充为一个表示该已解码数据包的对象。

函数原型及参数如下：

```c
MAVLINK_HELPER uint8_t mavlink_parse_char(uint8_t chan, uint8_t c, mavlink_message_t* r_message, mavlink_status_t* r_mavlink_status)
```

##### 参数说明：

- `uint8_t chan`：当前通道的 ID
- `uint8_t c`：要解析的字符（字节）
- `mavlink_message_t* r_message`：如果成功，保存解码后的消息；如果消息无法解码，则为 `NULL`
- `mavlink_status_t* r_mavlink_status`：通道统计信息，其中包含当前解析状态等信息

##### 返回值：

- `0`：数据包解码尚未完成
- `1`：数据包已成功解码

下面的代码片段展示了从串口（`serial`）读取数据时，该函数的典型用法：

```c
#include <mavlink/common/mavlink.h>

mavlink_status_t status;
mavlink_message_t msg;
int chan = MAVLINK_COMM_0;

while(serial.bytesAvailable > 0)
{
  uint8_t byte = serial.getNextByte();
  if (mavlink_parse_char(chan, byte, &msg, &status))
    {
    printf("Received message with ID %d, sequence: %d from component %d of system %d\n", msg.msgid, msg.seq, msg.compid, msg.sysid);
    // ... 在这里解码消息负载 ...
    }
}
```

##### 提示

`mavlink_helpers.h` 中还包含其他解析函数：`mavlink_frame_char()` 和 `mavlink_frame_char_buffer()`。

通常会直接使用 `mavlink_parse_char()`（它内部会调用这些函数，具体是mavlink_parse_char函数调用的mavlink_frame_char函数，mavlink_frame_char函数调用的mavlink_frame_char_buffer函数），不过阅读其他方法的实现，有助于更深入理解解析过程，因为具体解析过程是在mavlink_frame_char_buffer函数中实现。


#### 3.2.2 第二步 解码负载（Decoding the Payload）

在上一节中获取到的消息/数据包对象（`mavlink_message_t`）中，包含的是 **MAVLink 数据包/序列化格式** 下的字段，包括：

- 消息 ID（`msgid`）
- 负载（`payload64`）

如果想获得该数据包中某种具体消息的字段内容，就需要进一步对负载进行解码。

通常的做法是使用一个 `case` 分支语句，将想解码的消息 ID 映射到对应的解码函数。下面的代码片段展示了两个消息的处理方式：

- 第一个：将整个消息解码到一个 C 结构体中
- 第二个：只提取消息中的一个字段

```c
if (mavlink_parse_char(chan, byte, &msg, &status)) {
...

    switch(msg.msgid) {
      case MAVLINK_MSG_ID_GLOBAL_POSITION_INT: // GLOBAL_POSITION_INT 的消息 ID
        {
          // 获取负载中的所有字段（保存到 global_position 中）
          mavlink_msg_global_position_int_decode(&msg, &global_position);

        }
        break;
      case MAVLINK_MSG_ID_GPS_STATUS:
        {
          // 只获取负载中的一个字段
          visible_sats = mavlink_msg_gps_status_get_satellites_visible(&msg);
        }
        break;
     default:
        break;
    }

...
}
```

每种消息对应的解码/编码函数和消息 ID，可以在/mavlink/include/common目录下的独立头文件中找到。  
这些头文件的命名格式通常包含消息名，例如：

`mavlink_msg_message_name.h`

##### 提示

当包含`mavlink.h` 时，各个消息的定义会自动被包含进来，因此**不需要单独再包含这些消息头文件**。

最常用的解码函数命名模式为：

```c
mavlink_msg_message_name_decode()
```

它会把整个负载提取到一个 C 结构体中，而该结构体中的字段与原始 XML 消息定义中的字段一一对应。

此外，也提供了单独读取某个字段值的解码函数。

例如，通用消息 `GLOBAL_POSITION_INT` 会生成到：

`common/mavlink_msg_global_position_int.h`

其中包含如下定义：

```c
// 消息 ID 定义
#define MAVLINK_MSG_ID_GLOBAL_POSITION_INT 33

// 将整个消息解码为 C 结构体的函数
static inline void mavlink_msg_global_position_int_decode(const mavlink_message_t* msg, mavlink_global_position_int_t* global_position_int)

// 与原始消息字段对应的 C 结构体
MAVPACKED(
typedef struct __mavlink_global_position_int_t {
 uint32_t time_boot_ms; /*< [ms] 时间戳（系统启动后的时间）*/
 int32_t lat; /*< [degE7] 纬度*/
 int32_t lon; /*< [degE7] 经度*/
 int32_t alt; /*< [mm] 海拔高度（MSL）。注意，几乎所有 GPS 模块都会同时提供 WGS84 和 MSL 高度*/
 int32_t relative_alt; /*< [mm] 相对地面的高度*/
 int16_t vx; /*< [cm/s] 地面 X 方向速度（纬度方向，北向为正）*/
 int16_t vy; /*< [cm/s] 地面 Y 方向速度（经度方向，东向为正）*/
 int16_t vz; /*< [cm/s] 地面 Z 方向速度（高度方向，向下为正）*/
 uint16_t hdg; /*< [cdeg] 载具航向（偏航角），范围 0.0..359.99 度；如果未知，则设为 UINT16_MAX */
}) mavlink_global_position_int_t;

// 仅获取负载中某一个字段的函数（这里是高度）
static inline int32_t mavlink_msg_global_position_int_get_alt(const mavlink_message_t* msg)
```


### 3.3 解析函数代码分析
解析代码主要涉及到两个mavlink的头文件mavlink_helpers.h和mavlink_types.h，这两个头文件在前面2.2节有简单介绍了。    
/mavlink/include/mavlink_helpers.h里面包含了mavlink关键的打包和解析函数。  
/mavlink/include/mavlink_types.h里面是一些结构体，枚举等的定义，包括最基本的代表mavlink协议的mavlink消息结构体mavlink_message_t 。

mavlink_parse_char函数参数除开通道chan就三个，一个是输入字节，另外两个就是mavlink_message_t和mavlink_status_t，再加上一个返回值，返回值则则被mavlink_framing_t决定着。正好mavlink_message_t，mavlink_status_t，mavlink_framing_t都包含进来了。      
这三个参数我认为也对应了它的核心解析思想，依次按照字节c，基于状态机(mavlink_status_t)，进而解析出完整消息mavlink_message_t变量。  

mavlink_status_t里面又包含了mavlink_parse_state_t，mavlink_parse_state_t是状态机的解析状态枚举。  

消息结构体mavlink_message_t 状态枚举mavlink_parse_state_t（最后被包含在mavlink_status_t结构体里）的定义在/include/mavlink_types.h里  

mavlink_status_t包含了状态枚举和我认为重要的计数变量packet_idx，对于协议中不是单字节也就是多个字节的字段，就需要计数变量，最常见的就是payload也就是负载部分，这里的packet_idx也是用在mavlink的payload部分的。      

mavlink_status_t里面最核心必要不可缺的就两个，一个是mavlink_parse_state_t，一个是packet_idx，chatgpt5.4也是这么认为的。这也是实现依字节状态机解析的关键。

mavlink_framing_t是帧解析结果枚举，负责这一轮喂入字节之后，给调用者什么结论，有四种，还没有收到完整帧，收到了完整帧且校验通过，收到了完整帧但校验失败，收到了完整帧且校验通过但消息签名验证失败，这四种情况最终影响的mavlink_parse_char函数的返回值。  

命名风格可以说明一下，C里面喜欢把结构体、枚举、联合体通过 typedef 起一个更好用的名字，并且用 _t 结尾，表示它是“类型”。  

它们的关系图可以整理成如下所示  
![输入图片说明](picture/2026-04-13%2021-19-28%E5%B1%8F%E5%B9%95%E6%88%AA%E5%9B%BE.png)

/mavlink/include/mavlink_types.h  
```

typedef struct __mavlink_message {
	uint16_t checksum;      ///< sent at end of packet
	uint8_t magic;          ///< protocol magic marker
	uint8_t len;            ///< Length of payload
	uint8_t incompat_flags; ///< flags that must be understood
	uint8_t compat_flags;   ///< flags that can be ignored if not understood
	uint8_t seq;            ///< Sequence of packet
	uint8_t sysid;          ///< ID of message sender system/aircraft
	uint8_t compid;         ///< ID of the message sender component
	uint32_t msgid:24;      ///< ID of message in payload
	uint64_t payload64[(MAVLINK_MAX_PAYLOAD_LEN+MAVLINK_NUM_CHECKSUM_BYTES+7)/8];
	uint8_t ck[2];          ///< incoming checksum bytes
	uint8_t signature[MAVLINK_SIGNATURE_BLOCK_LEN];
}) mavlink_message_t;


typedef enum {
    MAVLINK_PARSE_STATE_UNINIT=0,
    MAVLINK_PARSE_STATE_IDLE,
    MAVLINK_PARSE_STATE_GOT_STX,
    MAVLINK_PARSE_STATE_GOT_LENGTH,
    MAVLINK_PARSE_STATE_GOT_INCOMPAT_FLAGS,
    MAVLINK_PARSE_STATE_GOT_COMPAT_FLAGS,
    MAVLINK_PARSE_STATE_GOT_SEQ,
    MAVLINK_PARSE_STATE_GOT_SYSID,
    MAVLINK_PARSE_STATE_GOT_COMPID,
    MAVLINK_PARSE_STATE_GOT_MSGID1,
    MAVLINK_PARSE_STATE_GOT_MSGID2,
    MAVLINK_PARSE_STATE_GOT_MSGID3,
    MAVLINK_PARSE_STATE_GOT_PAYLOAD,
    MAVLINK_PARSE_STATE_GOT_CRC1,
    MAVLINK_PARSE_STATE_GOT_BAD_CRC1,
    MAVLINK_PARSE_STATE_SIGNATURE_WAIT
} mavlink_parse_state_t; ///< The state machine for the comm parser

typedef enum {
    MAVLINK_FRAMING_INCOMPLETE=0,
    MAVLINK_FRAMING_OK=1,
    MAVLINK_FRAMING_BAD_CRC=2,
    MAVLINK_FRAMING_BAD_SIGNATURE=3
} mavlink_framing_t;

/***
这个枚举 mavlink_framing_t 用于表示 MAVLink 消息帧的解析状态，通常在接收数据流时由底层解析函数返回，告知调用者当前处理的是一个完整且有效的消息帧，还是遇到了错误或不完整的数据。

各成员的含义如下：

    MAVLINK_FRAMING_INCOMPLETE = 0
    表示当前尚未收到一个完整帧（例如还在等待更多数据），解析器需要继续接收后续字节。

    MAVLINK_FRAMING_OK = 1
    表示已成功解析一个完整的 MAVLink 消息帧，且 CRC 校验通过（若启用了签名，则签名也有效）。

    MAVLINK_FRAMING_BAD_CRC = 2
    表示虽然收到了一个完整帧，但 CRC 校验失败，说明数据在传输过程中可能发生了损坏。

    MAVLINK_FRAMING_BAD_SIGNATURE = 3
    表示帧结构完整且 CRC 正确，但消息签名验证失败（通常用于启用了签名机制的链路，表明消息来源不可信）。

在 MAVLink 的典型接收流程中（如 mavlink_parse_char() 函数），每输入一个字节就会返回一个此类状态值，调用者可以根据返回值决定是继续等待、处理有效消息，还是丢弃错误数据。
***/

#define MAVLINK_STATUS_FLAG_IN_MAVLINK1  1 // last incoming packet was MAVLink1
#define MAVLINK_STATUS_FLAG_OUT_MAVLINK1 2 // generate MAVLink1 by default
#define MAVLINK_STATUS_FLAG_IN_SIGNED    4 // last incoming packet was signed and validated
#define MAVLINK_STATUS_FLAG_IN_BADSIG    8 // last incoming packet had a bad signature

#define MAVLINK_STX_MAVLINK1 0xFE          // marker for old protocol

typedef struct __mavlink_status {
    uint8_t msg_received;               ///< Number of received messages
    uint8_t buffer_overrun;             ///< Number of buffer overruns
    uint8_t parse_error;                ///< Number of parse errors
    mavlink_parse_state_t parse_state;  ///< Parsing state machine
    uint8_t packet_idx;                 ///< Index in current packet
    uint8_t current_rx_seq;             ///< Sequence number of last packet received
    uint8_t current_tx_seq;             ///< Sequence number of last packet sent
    uint16_t packet_rx_success_count;   ///< Received packets
    uint16_t packet_rx_drop_count;      ///< Number of packet drops
    uint8_t flags;                      ///< MAVLINK_STATUS_FLAG_*
    uint8_t signature_wait;             ///< number of signature bytes left to receive
    struct __mavlink_signing *signing;  ///< optional signing state
    struct __mavlink_signing_streams *signing_streams; ///< global record of stream timestamps
} mavlink_status_t;



```

具体函数的实现在/mavlink/include/mavlink_helpers.h里，三个函数是依次包含的关系，mavlink_parse_char函数调用的mavlink_frame_char函数，mavlink_frame_char调用的mavlink_frame_char_buffer，所以最本质的是mavlink_frame_char_buffer，解析的核心逻辑也在这个函数里，我们也主要分析mavlink_frame_char_buffer函数。  

mavlink_parse_char, mavlink_frame_char, mavlink_frame_char_buffer三个函数间的关系:

1.  mavlink_parse_char和mavlink_frame_char的关系是返回值的转化，

mavlink_frame_char返回值，这里通常不是简单 0/1，而是一个 framing result，例如：

    MAVLINK_FRAMING_INCOMPLETE
    MAVLINK_FRAMING_OK
    MAVLINK_FRAMING_BAD_CRC
    MAVLINK_FRAMING_BAD_SIGNATURE

mavlink_parse_char把它转化为返回：1=成功解析出完整消息，0=还没完成或失败，这样最外层的使用者使用起来简单方便，不用关心那么多种mavlink_framing_t状态，就0没有解析出消息或者1解析出完整消息，当返回1时就代表有消息解析出来了，然后我们可以取出解析出的消息帧里面的值进行进一步使用了，比如取出payload里面的值，让最外层的mavlink_parse_char函数对于使用者而言简单方便友好。     

2. mavlink_frame_char和mavlink_frame_char_buffer的关系是，剥离掉通道，mavlink_frame_char_buffer不用关心处理通道，只作单纯的字节状态机解析，是个单纯的字节状态机函数。   

MAVLink 支持多达 16 个以上的独立通道，可能不止一个通信口，比如串口1在收数据，串口2也在收数据，UDP 也在收数据，每一路数据都要做自己的mavlink接收解析，不能混在一起，所以 mavlink_frame_char() 做的事就是，先看这个字节属于哪个通道 chan，找到这个通道对应的mavlink_frame_char_buffer函数，把字节送给它进行处理解析。  


mavlink_parse_char函数调用的mavlink_frame_char函数
在/mavlink/include/mavlink_helpers.h里  
```
/*
 * 内部函数：用于获取每个通信通道对应的解析状态对象
 */
#ifndef MAVLINK_GET_CHANNEL_STATUS
MAVLINK_HELPER mavlink_status_t* mavlink_get_channel_status(uint8_t chan)
{
#ifdef MAVLINK_EXTERNAL_RX_STATUS
	// 如果定义了 MAVLINK_EXTERNAL_RX_STATUS，
	// 说明接收状态数组 m_mavlink_status 不在这里定义，
	// 而是由外部用户自己提供
#else
	// 静态数组：为每个通信通道保存一份独立的 MAVLink 接收状态
	// static 的作用：
	// 1. 生命周期贯穿整个程序运行期，不会在函数返回后销毁
	// 2. 这样每个通道的解析状态可以在多次调用之间保持不变
	// MAVLINK_COMM_NUM_BUFFERS 表示总共支持多少个通信通道
	static mavlink_status_t m_mavlink_status[MAVLINK_COMM_NUM_BUFFERS];
#endif

	// 返回指定通道 chan 对应的状态对象地址
	// 调用者可以通过这个指针访问/更新该通道的解析状态
	return &m_mavlink_status[chan];
}
#endif

/*
 * 内部函数：用于获取每个通信通道对应的消息缓冲区
 */
#ifndef MAVLINK_GET_CHANNEL_BUFFER
MAVLINK_HELPER mavlink_message_t* mavlink_get_channel_buffer(uint8_t chan)
{
	
#ifdef MAVLINK_EXTERNAL_RX_BUFFER
	// 如果定义了 MAVLINK_EXTERNAL_RX_BUFFER，
	// 说明接收消息缓冲数组 m_mavlink_buffer 不在这里定义，
	// 而是由外部用户自己提供
#else
	// 静态数组：为每个通信通道保存一份独立的 MAVLink 消息缓冲区
	// 这个缓冲区通常用来存放“当前正在接收和拼装中的消息”
	// static 的作用是保证这块内存在函数返回后依然有效，
	// 从而支持按字节持续解析一帧完整的 MAVLink 消息
	static mavlink_message_t m_mavlink_buffer[MAVLINK_COMM_NUM_BUFFERS];
#endif

	// 返回指定通道 chan 对应的消息缓冲区地址
	return &m_mavlink_buffer[chan];
}
#endif // MAVLINK_GET_CHANNEL_BUFFER

/**
 * @brief 解析单个字符，尝试构建完整的 MAVLink 消息
 * 
 * 该函数是 MAVLink 协议解析的高层封装，内部调用底层帧解析函数 mavlink_frame_char。
 * 如果检测到 CRC 或签名错误，会进行错误恢复处理，并重新同步到下一帧起始。
 * 
 * @param chan 通信通道号（用于区分不同物理链路）
 * @param c    当前接收到的字节（字符）
 * @param r_message 输出参数：若成功解析出完整消息，则填充此结构
 * @param r_mavlink_status 输出参数：记录解析状态（如已接收字节数、CRC 计算值等）
 * @return uint8_t 
 *         - 1 (MAVLINK_FRAMING_OK)       : 成功解析出一条完整消息
 *         - 0 (MAVLINK_FRAMING_INCOMPLETE): 尚未构成完整消息，需继续接收
 *         - 其他错误码（极少直接返回）     : 实际发生 CRC 错误时返回 0，错误信息记录在 status 中
 */
MAVLINK_HELPER uint8_t mavlink_parse_char(uint8_t chan, uint8_t c, mavlink_message_t* r_message, mavlink_status_t* r_mavlink_status)
{
    // 调用底层帧解析函数，返回值含义：
    //   MAVLINK_FRAMING_OK (1)          -> 完整消息已就绪
    //   MAVLINK_FRAMING_INCOMPLETE (0)  -> 需要更多数据
    //   MAVLINK_FRAMING_BAD_CRC (2)     -> CRC 校验失败
    //   MAVLINK_FRAMING_BAD_SIGNATURE (3)-> 签名校验失败（若启用签名）
    uint8_t msg_received = mavlink_frame_char(chan, c, r_message, r_mavlink_status);

    // 当检测到 CRC 错误或签名错误时，执行错误恢复
    if (msg_received == MAVLINK_FRAMING_BAD_CRC ||
        msg_received == MAVLINK_FRAMING_BAD_SIGNATURE) {

        // 获取当前通道的接收缓冲区（存储正在组装的消息）
        mavlink_message_t* rxmsg = mavlink_get_channel_buffer(chan);
        // 获取当前通道的解析状态机
        mavlink_status_t* status = mavlink_get_channel_status(chan);

        // 记录解析错误（例如增加错误计数，用于统计）
        _mav_parse_error(status);

        // 将消息接收状态标记为“未完成”，表示上一帧解析失败
        status->msg_received = MAVLINK_FRAMING_INCOMPLETE;
        // 重置解析状态机到空闲状态，准备重新同步
        status->parse_state = MAVLINK_PARSE_STATE_IDLE;

        // 特殊处理：如果当前字节正是帧起始标识 STX (0xFE)
        // 则直接进入“已收到 STX”状态，并初始化新消息的校验和
        // 这样可以快速从错误中恢复，避免丢弃可能紧随其后的有效帧头
        if (c == MAVLINK_STX) {
            status->parse_state = MAVLINK_PARSE_STATE_GOT_STX;
            rxmsg->len = 0;                     // 清空消息长度
            mavlink_start_checksum(rxmsg);      // 重新开始计算校验和
        }

        // 返回 0 表示本次未产生完整消息（因为发生了错误）
        return 0;
    }

    // 无错误时，直接返回底层解析结果（可能是 MAVLINK_FRAMING_OK即 1 或 MAVLINK_FRAMING_INCOMPLETE即 0 ）
    return msg_received;
}
```


注意m_mavlink_status和m_mavlink_buffer的定义是加了static的  
如果不加static是不行的，如果不加static，因为 m_mavlink_status 是局部自动变量，函数一返回它就失效了。
你返回它的地址，相当于返回一个悬空指针。

而写成：

static mavlink_status_t m_mavlink_status[MAVLINK_COMM_NUM_BUFFERS];
static mavlink_message_t m_mavlink_buffer[MAVLINK_COMM_NUM_BUFFERS];

这些数组就具有：

    静态存储期
    程序整个运行期间都存在
    函数返回后内容仍然保留

这样下一次再调用：

mavlink_get_channel_status(chan)
mavlink_get_channel_buffer(chan)

拿到的还是同一块内存。

这正符合 MAVLink 解析器的需求。

加了static之后，这块内存只会初始化一次，通常为 0。

这样每个通道初始状态天然是清零的，比较适合解析器状态机启动。

如果是普通局部变量，每次进函数都要重新创建，不符合需求。


mavlink_frame_char调用的mavlink_frame_char_buffer
在/mavlink/include/mavlink_helpers.h里  
```
MAVLINK_HELPER uint8_t mavlink_frame_char(uint8_t chan, uint8_t c, mavlink_message_t* r_message, mavlink_status_t* r_mavlink_status)
{
	return mavlink_frame_char_buffer(mavlink_get_channel_buffer(chan),
					 mavlink_get_channel_status(chan),
					 c,
					 r_message,
					 r_mavlink_status);
}
```

mavlink_frame_char_buffer函数在/mavlink/include/mavlink_helpers.h里  

crc校验也每接收到一个字节就算一次

mavlink_frame_char_buffer的函数参数为什么有两个mavlink_message_t和mavlink_status_t类型呢，这里做下说明:    
每输入一个字节，就会更新一次mavlink_message_t结构体变量和mavlink_status_t结构体变量，但只有真正解析出完整一帧，才会把mavlink_message_t结构体变量和mavlink_status_t结构体变量取出来用，rxmsg和status就是存放每次输入一个字节后的更新的，r_message/r_mavlink_status是解析出完整一帧才赋值更新的，此时rxmsg/status等于r_message/r_mavlink_status。  
这么做虽然有这么做的好处，但是个人感觉有点繁琐，个人还是比较喜欢就用一个mavlink_message_t结构体变量和mavlink_status_t结构体变量。  



```

/**
 * MAVLink 帧字符缓冲区解析函数
 *
 * 该函数是 mavlink_frame_char() 的变体，使用调用者提供的解析缓冲区，
 * 避免使用全局变量，适用于库级别的 MAVLink 解析器实现。
 *
 * 每次调用处理一个字节（字符），通过状态机逐字节解析 MAVLink 帧。
 * 同时兼容 MAVLink v1 和 MAVLink v2 协议格式。
 *
 * @param rxmsg            调用者提供的消息接收缓冲区，用于存储正在解析的消息
 * @param status           调用者提供的解析状态缓冲区，维护状态机当前状态及统计信息
 * @param c                当前待解析的字节
 * @param r_message        输出参数：若成功解码消息则填充完整消息数据，否则为 NULL
 * @param r_mavlink_status 输出参数：若成功解码消息则填充通道统计信息
 *
 * @return MAVLINK_FRAMING_INCOMPLETE (0)  — 消息尚未完整接收
 *         MAVLINK_FRAMING_OK        (1)  — 消息解码成功且 CRC 校验正确
 *         MAVLINK_FRAMING_BAD_CRC   (2)  — 消息接收完毕但 CRC 校验失败
 */
MAVLINK_HELPER uint8_t mavlink_frame_char_buffer(mavlink_message_t* rxmsg, 
                                                 mavlink_status_t* status,
                                                 uint8_t c, 
                                                 mavlink_message_t* r_message, 
                                                 mavlink_status_t* r_mavlink_status)
{
    /*
     * 初始化本次接收状态为"未完成"。
     * 只有在 switch 状态机的特定分支中才会被修改为 OK 或 BAD_CRC。
     */
    status->msg_received = MAVLINK_FRAMING_INCOMPLETE;

    /*
     * =========================================================
     * 核心状态机：逐字节处理 MAVLink 帧
     *
     * MAVLink v1 帧结构：
     *   [STX=0xFE][LEN][SEQ][SYSID][COMPID][MSGID(1字节)][PAYLOAD...][CRC_LO][CRC_HI]
     *
     * MAVLink v2 帧结构：
     *   [STX=0xFD][LEN][INCOMPAT_FLAGS][COMPAT_FLAGS][SEQ][SYSID][COMPID]
     *   [MSGID(3字节)][PAYLOAD...][CRC_LO][CRC_HI][SIGNATURE(13字节，可选)]
     * =========================================================
     */
    switch (status->parse_state)
    {
    /*
     * 状态：未初始化 / 空闲
     * 等待帧起始字节 STX。
     * MAVLink v2 的 STX = 0xFD，MAVLink v1 的 STX = 0xFE。
     */
    case MAVLINK_PARSE_STATE_UNINIT:
    case MAVLINK_PARSE_STATE_IDLE:
        if (c == MAVLINK_STX)
        {
            /* 检测到 MAVLink v2 起始字节 0xFD */
            status->parse_state = MAVLINK_PARSE_STATE_GOT_STX;
            rxmsg->len = 0;
            rxmsg->magic = c;                           // 记录起始标志，帧头
            status->flags &= ~MAVLINK_STATUS_FLAG_IN_MAVLINK1; // 清除 v1 标志，使用 v2 模式
            mavlink_start_checksum(rxmsg);              // 初始化 CRC 累加器
        }
        else if (c == MAVLINK_STX_MAVLINK1)
        {
            /* 检测到 MAVLink v1 起始字节 0xFE */
            status->parse_state = MAVLINK_PARSE_STATE_GOT_STX;
            rxmsg->len = 0;
            rxmsg->magic = c;                           // 记录起始标志，帧头
            status->flags |= MAVLINK_STATUS_FLAG_IN_MAVLINK1;  // 置位 v1 标志
            mavlink_start_checksum(rxmsg);              // 初始化 CRC 累加器
        }
        /* 若既不是 v1 也不是 v2 的 STX，直接丢弃该字节，继续等待 */
        break;

    /*
     * 状态：已接收 STX
     * 下一个字节为 PAYLOAD 长度字段（不含头部和 CRC）。
     */
    case MAVLINK_PARSE_STATE_GOT_STX:
        if (status->msg_received    /* 上一帧还未处理完（异常情况） */
#if (MAVLINK_MAX_PAYLOAD_LEN < 255)
            || c > MAVLINK_MAX_PAYLOAD_LEN  /* 载荷长度超出编译期限制 */
#endif
            )
        {
            /*
             * 发生缓冲区溢出错误：
             * 统计溢出次数，触发解析错误回调，重置状态。
             */
            status->buffer_overrun++;
            _mav_parse_error(status);
            status->msg_received = 0;
            status->parse_state = MAVLINK_PARSE_STATE_IDLE;
        }
        else
        {
            /*
             * 正常接收长度字段。
             * 注意：长度值不包含 STX、LEN、SEQ、SYSID、COMPID、MSGID、CRC1、CRC2。
             */
            rxmsg->len = c;
            status->packet_idx = 0;             // 重置载荷接收索引
            mavlink_update_checksum(rxmsg, c);  // 将 LEN 字节纳入 CRC 计算

            if (status->flags & MAVLINK_STATUS_FLAG_IN_MAVLINK1) {
                /*
                 * MAVLink v1 没有 incompat_flags 和 compat_flags 字段，
                 * 直接跳到 GOT_COMPAT_FLAGS 状态（模拟这两个字段为 0）。
                 */
                rxmsg->incompat_flags = 0;
                rxmsg->compat_flags = 0;
                status->parse_state = MAVLINK_PARSE_STATE_GOT_COMPAT_FLAGS;
            } else {
                /* MAVLink v2：下一步接收 incompat_flags */
                status->parse_state = MAVLINK_PARSE_STATE_GOT_LENGTH;
            }
        }
        break;

    /*
     * 状态：已接收长度（MAVLink v2 专有）
     * 下一个字节为不兼容标志（incompat_flags）。
     * 不兼容标志用于指示接收方必须支持的特性（如签名），
     * 若包含未知标志则必须丢弃该消息。
     */
    case MAVLINK_PARSE_STATE_GOT_LENGTH:
        rxmsg->incompat_flags = c;
        if ((rxmsg->incompat_flags & ~MAVLINK_IFLAG_MASK) != 0) {
            /*
             * 存在未知的不兼容标志，接收方无法处理该消息，
             * 触发解析错误并回到空闲状态。
             */
            _mav_parse_error(status);
            status->msg_received = 0;
            status->parse_state = MAVLINK_PARSE_STATE_IDLE;
            break;
        }
        mavlink_update_checksum(rxmsg, c);  // 将 incompat_flags 纳入 CRC
        status->parse_state = MAVLINK_PARSE_STATE_GOT_INCOMPAT_FLAGS;
        break;

    /*
     * 状态：已接收不兼容标志（MAVLink v2 专有）
     * 下一个字节为兼容标志（compat_flags）。
     * 兼容标志表示可选特性，即使接收方不理解也可安全忽略。
     */
    case MAVLINK_PARSE_STATE_GOT_INCOMPAT_FLAGS:
        rxmsg->compat_flags = c;
        mavlink_update_checksum(rxmsg, c);  // 将 compat_flags 纳入 CRC
        status->parse_state = MAVLINK_PARSE_STATE_GOT_COMPAT_FLAGS;
        break;

    /*
     * 状态：已接收兼容标志
     * 下一个字节为序列号（seq），用于检测数据包丢失。
     */
    case MAVLINK_PARSE_STATE_GOT_COMPAT_FLAGS:
        rxmsg->seq = c;
        mavlink_update_checksum(rxmsg, c);  // 将 seq 纳入 CRC
        status->parse_state = MAVLINK_PARSE_STATE_GOT_SEQ;
        break;

    /*
     * 状态：已接收序列号
     * 下一个字节为系统 ID（sysid），标识发送该消息的飞控系统。
     */
    case MAVLINK_PARSE_STATE_GOT_SEQ:
        rxmsg->sysid = c;
        mavlink_update_checksum(rxmsg, c);  // 将 sysid 纳入 CRC
        status->parse_state = MAVLINK_PARSE_STATE_GOT_SYSID;
        break;

    /*
     * 状态：已接收系统 ID
     * 下一个字节为组件 ID（compid），标识系统内的具体组件（如飞控、相机等）。
     */
    case MAVLINK_PARSE_STATE_GOT_SYSID:
        rxmsg->compid = c;
        mavlink_update_checksum(rxmsg, c);  // 将 compid 纳入 CRC
        status->parse_state = MAVLINK_PARSE_STATE_GOT_COMPID;
        break;

    /*
     * 状态：已接收组件 ID
     * 下一个字节为消息 ID（msgid）的低 8 位（或 MAVLink v1 的完整 msgid）。
     *
     * MAVLink v1：msgid 只有 1 字节（0~255）
     * MAVLink v2：msgid 有 3 字节（0~16777215），此处接收第 1 字节
     */
    case MAVLINK_PARSE_STATE_GOT_COMPID:
        rxmsg->msgid = c;                   // 存储 msgid 低 8 位
        mavlink_update_checksum(rxmsg, c);  // 将 msgid[0] 纳入 CRC
        if (status->flags & MAVLINK_STATUS_FLAG_IN_MAVLINK1) {
            /* MAVLink v1：msgid 接收完毕，直接进入载荷或完成状态 */
            if (rxmsg->len > 0) {
                status->parse_state = MAVLINK_PARSE_STATE_GOT_MSGID3;  // 有载荷，接收数据
            } else {
                status->parse_state = MAVLINK_PARSE_STATE_GOT_PAYLOAD; // 无载荷，直接校验
            }
#ifdef MAVLINK_CHECK_MESSAGE_LENGTH
            /* 可选：校验消息长度是否在合法范围内 */
            if (rxmsg->len < mavlink_min_message_length(rxmsg) ||
                rxmsg->len > mavlink_max_message_length(rxmsg)) {
                _mav_parse_error(status);
                status->parse_state = MAVLINK_PARSE_STATE_IDLE;
                break;
            }
#endif
        } else {
            /* MAVLink v2：还需要接收 msgid 的第 2、3 字节 */
            status->parse_state = MAVLINK_PARSE_STATE_GOT_MSGID1;
        }
        break;

    /*
     * 状态：已接收 msgid 第 1 字节（MAVLink v2 专有）
     * 下一个字节为 msgid 的中间 8 位（bits[15:8]）。
     */
    case MAVLINK_PARSE_STATE_GOT_MSGID1:
        rxmsg->msgid |= ((uint32_t)c) << 8;    // 拼入 msgid 中间字节
        mavlink_update_checksum(rxmsg, c);
        status->parse_state = MAVLINK_PARSE_STATE_GOT_MSGID2;
        break;

    /*
     * 状态：已接收 msgid 第 2 字节（MAVLink v2 专有）
     * 下一个字节为 msgid 的高 8 位（bits[23:16]），至此 24 位 msgid 接收完毕。
     */
    case MAVLINK_PARSE_STATE_GOT_MSGID2:
        rxmsg->msgid |= ((uint32_t)c) << 16;   // 拼入 msgid 高字节，完成 24 位 msgid
        mavlink_update_checksum(rxmsg, c);
        if (rxmsg->len > 0) {
            status->parse_state = MAVLINK_PARSE_STATE_GOT_MSGID3;  // 有载荷，接收数据
        } else {
            status->parse_state = MAVLINK_PARSE_STATE_GOT_PAYLOAD; // 无载荷，直接校验
        }
#ifdef MAVLINK_CHECK_MESSAGE_LENGTH
        /* 可选：校验消息长度合法性 */
        if (rxmsg->len < mavlink_min_message_length(rxmsg) ||
            rxmsg->len > mavlink_max_message_length(rxmsg)) {
            _mav_parse_error(status);
            status->parse_state = MAVLINK_PARSE_STATE_IDLE;
            break;
        }
#endif
        break;

    /*
     * 状态：已接收完整 msgid，正在接收载荷字节
     * 每次调用接收一个载荷字节，直到接收完 rxmsg->len 个字节。
     */
    case MAVLINK_PARSE_STATE_GOT_MSGID3:
        _MAV_PAYLOAD_NON_CONST(rxmsg)[status->packet_idx++] = (char)c; // 存入载荷缓冲区
        mavlink_update_checksum(rxmsg, c);  // 将载荷字节纳入 CRC
        if (status->packet_idx == rxmsg->len)
        {
            /* 载荷接收完毕，等待 CRC 校验字节 */
            status->parse_state = MAVLINK_PARSE_STATE_GOT_PAYLOAD;
        }
        break;

    /*
     * 状态：载荷接收完毕，等待 CRC 低字节（CRC_LO）
     *
     * MAVLink CRC 计算包含一个消息特定的 crc_extra 字节（防止不同版本消息格式混淆）。
     * 此处先将 crc_extra 纳入 CRC，再与接收到的 CRC_LO 进行比对。
     */
    case MAVLINK_PARSE_STATE_GOT_PAYLOAD: {
        const mavlink_msg_entry_t *e = mavlink_get_msg_entry(rxmsg->msgid);
        /* 从消息定义表中查找 crc_extra；未知消息则视为 0 */
        uint8_t crc_extra = e ? e->crc_extra : 0;
        mavlink_update_checksum(rxmsg, crc_extra);  // 将 crc_extra 纳入最终 CRC

        /* 比对 CRC 低字节 */
        if (c != (rxmsg->checksum & 0xFF)) {
            status->parse_state = MAVLINK_PARSE_STATE_GOT_BAD_CRC1;  // CRC_LO 错误
        } else {
            status->parse_state = MAVLINK_PARSE_STATE_GOT_CRC1;      // CRC_LO 正确
        }
        rxmsg->ck[0] = c;  // 保存接收到的 CRC_LO（用于后续可能的转发）

        /*
         * 零填充：部分消息在传输时可能省略尾部的零值字节（MAVLink v2 截断特性）。
         * 此处将缓冲区中未接收到的字节补零，保证消息结构完整性。
         */
        if (e && status->packet_idx < e->max_msg_len) {
            memset(&_MAV_PAYLOAD_NON_CONST(rxmsg)[status->packet_idx], 0,
                   e->max_msg_len - status->packet_idx);
        }
        break;
    }

    /*
     * 状态：已接收 CRC 低字节（正确或错误），等待 CRC 高字节（CRC_HI）
     * 综合 CRC_LO 和 CRC_HI 的比对结果，最终判断消息完整性。
     */
    case MAVLINK_PARSE_STATE_GOT_CRC1:
    case MAVLINK_PARSE_STATE_GOT_BAD_CRC1:
        if (status->parse_state == MAVLINK_PARSE_STATE_GOT_BAD_CRC1
            || c != (rxmsg->checksum >> 8))
        {
            /* CRC_LO 或 CRC_HI 至少有一个不匹配 → CRC 校验失败 */
            status->msg_received = MAVLINK_FRAMING_BAD_CRC;
        } else {
            /* 两字节 CRC 均匹配 → 消息接收成功 */
            status->msg_received = MAVLINK_FRAMING_OK;
        }
        rxmsg->ck[1] = c;  // 保存接收到的 CRC_HI

        if (rxmsg->incompat_flags & MAVLINK_IFLAG_SIGNED) {
            /*
             * 该消息带有签名标志（MAVLink v2 签名机制）。
             * 需要继续接收 13 字节的签名块，暂时保持 INCOMPLETE 状态。
             * 注意：若 CRC 已经失败，保留 BAD_CRC 状态，避免被覆盖为 INCOMPLETE。
             */
            status->parse_state = MAVLINK_PARSE_STATE_SIGNATURE_WAIT;
            status->signature_wait = MAVLINK_SIGNATURE_BLOCK_LEN;  // 等待 13 字节签名

            if (status->msg_received != MAVLINK_FRAMING_BAD_CRC) {
                status->msg_received = MAVLINK_FRAMING_INCOMPLETE;
            }
        } else {
            /*
             * 无签名的消息，CRC 验证结束后直接判定。
             * 若系统启用了签名验证策略，还需检查是否允许接受未签名消息。
             */
            if (status->signing &&
                (status->signing->accept_unsigned_callback == NULL ||
                 !status->signing->accept_unsigned_callback(status, rxmsg->msgid)))
            {
                /*
                 * 签名验证已开启，但消息未签名，且应用层未明确放行 → 签名校验失败。
                 * 同样需避免覆盖已有的 BAD_CRC 状态。
                 */
                if (status->msg_received != MAVLINK_FRAMING_BAD_CRC) {
                    status->msg_received = MAVLINK_FRAMING_BAD_SIGNATURE;
                }
            }
            /* 回到空闲状态，等待下一帧 */
            status->parse_state = MAVLINK_PARSE_STATE_IDLE;
            /* 将解析完成的消息拷贝给调用者 */
            if (r_message != NULL) {
                memcpy(r_message, rxmsg, sizeof(mavlink_message_t));
            }
        }
        break;

    /*
     * 状态：等待签名字节（MAVLink v2 签名块，共 13 字节）
     * 签名块格式：[LinkID(1)][Timestamp(6)][Signature(6)]
     * 逐字节存入 rxmsg->signature[]。
     */
    case MAVLINK_PARSE_STATE_SIGNATURE_WAIT:
        /* 按倒序方式填入签名缓冲区 */
        rxmsg->signature[MAVLINK_SIGNATURE_BLOCK_LEN - status->signature_wait] = c;
        status->signature_wait--;

        if (status->signature_wait == 0)
        {
            /* 13 字节签名接收完毕，开始验证 */
#ifndef MAVLINK_NO_SIGNATURE_CHECK
            bool sig_ok = mavlink_signature_check(status->signing,
                                                  status->signing_streams, rxmsg);
#else
            bool sig_ok = true;  // 编译时禁用签名检查
#endif
            if (!sig_ok &&
                (status->signing->accept_unsigned_callback &&
                 status->signing->accept_unsigned_callback(status, rxmsg->msgid)))
            {
                /*
                 * 签名验证失败，但应用层通过回调函数明确接受该消息
                 * （例如：调试消息或白名单消息）。
                 */
                sig_ok = true;
            }

            if (sig_ok) {
                status->msg_received = MAVLINK_FRAMING_OK;           // 签名合法
            } else {
                status->msg_received = MAVLINK_FRAMING_BAD_SIGNATURE; // 签名非法
            }

            status->parse_state = MAVLINK_PARSE_STATE_IDLE;  // 回到空闲状态
            if (r_message != NULL) {
                memcpy(r_message, rxmsg, sizeof(mavlink_message_t));  // 输出消息
            }
        }
        break;

    } /* end switch */

    /*
     * =========================================================
     * 消息接收成功后的统计更新
     * =========================================================
     */
    if (status->msg_received == MAVLINK_FRAMING_OK)
    {
        status->current_rx_seq = rxmsg->seq;  // 记录当前接收到的序列号

        /*
         * 初始化条件：首次成功接收时，丢包计数无意义，清零。
         * 此后 packet_rx_drop_count 由外部序列号比对逻辑维护。
         */
        if (status->packet_rx_success_count == 0) {
            status->packet_rx_drop_count = 0;
        }
        status->packet_rx_success_count++;  // 成功接收包计数 +1
    }

    /*
     * =========================================================
     * 向调用者输出当前解析进度和状态信息
     * =========================================================
     */
    if (r_message != NULL) {
        /* 提供当前已接收的消息长度（即使帧未完成），便于调用者了解进度 */
        r_message->len = rxmsg->len;
    }
    if (r_mavlink_status != NULL) {
        r_mavlink_status->parse_state            = status->parse_state;
        r_mavlink_status->packet_idx             = status->packet_idx;
        r_mavlink_status->current_rx_seq         = status->current_rx_seq + 1; // 预期下一包序列号
        r_mavlink_status->packet_rx_success_count = status->packet_rx_success_count;
        r_mavlink_status->packet_rx_drop_count   = status->parse_error; // 本次调用的解析错误数
        r_mavlink_status->flags                  = status->flags;
    }

    /* 本次调用的解析错误计数已汇报，重置为 0 */
    status->parse_error = 0;

    /*
     * =========================================================
     * 处理 CRC 错误时的校验和修正
     *
     * 若 CRC 校验失败，用线路上实际收到的校验和覆盖计算值。
     * 这样当调用者决定转发该"坏帧"时，mavlink_msg_to_send_buffer()
     * 不会用重新计算的 CRC 覆盖原始数据，保持帧的原样转发。
     * =========================================================
     */
    if (status->msg_received == MAVLINK_FRAMING_BAD_CRC) {
        if (r_message != NULL) {
            r_message->checksum = rxmsg->ck[0] | (rxmsg->ck[1] << 8);
        }
    }

    /* 返回当前消息接收状态（0=未完成, 1=成功, 2=CRC错误） */
    return status->msg_received;
}
```







### 3.4 mavlink解析流程图 

主流程状态-字段变化表

| 状态 | 收到的字节 | `mavlink_message_t` 变化 | `mavlink_status_t` 变化 |
|---|---|---|---|
| `IDLE` | `magic`起始标志，帧头 | `magic=c`，初始化当前帧 | `parse_state=GOT_STX`, `packet_idx=0`, `msg_received=INCOMPLETE` |
| `GOT_STX` | `len` | `len=c` | 检查长度；合法则 `parse_state=GOT_LENGTH`，非法则 `parse_error/buffer_overrun++` 回 `IDLE` |
| `GOT_LENGTH` | `incompat_flags` | `incompat_flags=c` | `parse_state=GOT_INCOMPAT_FLAGS` |
| `GOT_INCOMPAT_FLAGS` | `compat_flags` | `compat_flags=c` | `parse_state=GOT_COMPAT_FLAGS` |
| `GOT_COMPAT_FLAGS` | `seq` | `seq=c` | `parse_state=GOT_SEQ` |
| `GOT_SEQ` | `sysid` | `sysid=c` | `parse_state=GOT_SYSID` |
| `GOT_SYSID` | `compid` | `compid=c` | `parse_state=GOT_COMPID` |
| `GOT_COMPID` | `msgid byte0` | `msgid低8位` | `parse_state=GOT_MSGID1` |
| `GOT_MSGID1` | `msgid byte1` | `msgid[15:8]` | `parse_state=GOT_MSGID2` |
| `GOT_MSGID2` | `msgid byte2` | `msgid[23:16]` | `packet_idx=0`，进入 payload 阶段 |
| payload阶段 | payload[i] | `payload[i]=c` | `packet_idx++`，收满后 `parse_state=GOT_PAYLOAD` |
| `GOT_PAYLOAD` | `crc low` | `ck[0]=c` | `parse_state=GOT_CRC1` |
| `GOT_CRC1` | `crc high` | `ck[1]=c` | 比较 CRC；若通过则成功/进签名；若失败则 `msg_received=BAD_CRC`, `parse_state=IDLE` |
| `SIGNATURE_WAIT` | signature[i] | `signature[i]=c` | `signature_wait--`，收满后验证签名并回到 `IDLE`, `parse_state=IDLE` |


解析流程图  
```mermaid  
graph TD
    %% 初始状态
    Start((开始)) --> IDLE[状态: IDLE]
    
    %% STX 处理
    IDLE -->|接收字节 c| CheckSTX{c == STX?}
    CheckSTX -->|0xFD MAVLink2| SET_V2[设置 MAVLink2 标志]
    CheckSTX -->|0xFE MAVLink1| SET_V1[设置 MAVLink1 标志 : MAVLINK_STATUS_FLAG_IN_MAVLINK1]
    
    %% 跳转至 GOT_STX
    SET_V2 --> GOT_STX[状态: GOT_STX]
    SET_V1 --> GOT_STX
    GOT_STX -->|记录 magic| INIT_CRC[初始化校验和]
    
    %% 长度处理
    INIT_CRC -->|接收 len| GOT_LEN[状态: GOT_LENGTH]
    
    %% MAVLink 1.0 vs 2.0 分支
    GOT_LEN --> CheckVer{当前是 V1?}
    
    %% V1 分支
    CheckVer -->|是| SKIP_FLAGS[跳过 Flag, 直接跳转]
    SKIP_FLAGS --> GOT_SEQ
    
    %% V2 分支
    CheckVer -->|否| GOT_INCOMPAT[状态: GOT_INCOMPAT_FLAGS]
    GOT_INCOMPAT --> GOT_COMPAT[状态: GOT_COMPAT_FLAGS]
    GOT_COMPAT --> GOT_SEQ
    
    %% 头部核心字段
    GOT_SEQ[状态: GOT_SEQ] --> GOT_SYSID[状态: GOT_SYSID]
    GOT_SYSID --> GOT_COMPID[状态: GOT_COMPID]
    GOT_COMPID --> GOT_MSGID1[状态: GOT_MSGID1]
    GOT_MSGID1 --> GOT_MSGID2[状态: GOT_MSGID2]
    GOT_MSGID2 --> GOT_MSGID3[状态: GOT_MSGID3]
    
    %% 有效载荷
    GOT_MSGID3 --> PAYLOAD[状态: GOT_PAYLOAD]
    PAYLOAD -->|循环接收 packet_idx++ | PAYLOAD
    PAYLOAD -->|接收完成| GOT_CRC1[状态: GOT_CRC1]
    
    GOT_CRC1 -->|接收 CRC高字节| GOT_CRC2[状态: GOT_CRC2]
    
    %% 校验与签名
    GOT_CRC2 --> FINISH{校验 CRC}
    FINISH -->|失败| IDLE
    FINISH -->|匹配| CheckSig{需签名?}
    
    CheckSig -->|是| SIGNING[状态: SIGNING_WAIT]
    CheckSig -->|否| OK[解析成功: FRAMING_OK]
    
    SIGNING -->|接收 13 字节签名| OK
    OK --> IDLE
```




## 4 逐字节状态机型协议解析方法  
 **总结下mavlink的逐字节状态机的解析，核心就是状态机+payload计数变量，两者合起来，本质就是一个字节一个状态，但像payload部分有的是不定长的，这样还是一个状态+计数变量的方式更方便，哪怕是定长的，这么写程序也会简便很多然后可读性也好，所以对于payload这样的多字节的模块，给一个状态，搭配一个计数变量即可。** 

### 4.1 一个简单协议例子  
假设一个最简单的协议帧，包头 + 长度 + 内容 + 校验  

定义好消息结构体 

```
/* ============================================
 * 消息结构体 (对应 mavlink_message_t)
 * ============================================ */
typedef struct {
    uint8_t payload_len;                    // 负载长度
    uint8_t payload[PROTOCOL_MAX_LEN];      // 负载数据
} protocol_message_t;
```



定义好状态机

```
/* ============================================
 * 解析状态枚举 (对应 mavlink_parse_state_t)
 * ============================================ */
typedef enum {
    PROTOCOL_PARSE_STATE_IDLE = 0,          // 等待帧头
    PROTOCOL_PARSE_STATE_GOT_HEADER,        // 收到帧头，等待长度
    PROTOCOL_PARSE_STATE_GOT_LENGTH,        // 收到长度，接收负载中
    PROTOCOL_PARSE_STATE_GOT_PAYLOAD,       // 负载收完，等待校验
} protocol_parse_state_t;
```



多字节字段定义好计数器

```
    uint8_t packet_idx;                     // 当前包内索引（用于负载接收）
```

下面这步非必然，但是从编程角度，让程序更优美，可读性更高，我们可以把解析状态枚举和计数器一同像mavlink那样封装进一个状态结构体里   
```
/* ============================================
 * 解析状态结构体 (对应 mavlink_status_t)
 * ============================================ */
typedef struct {
    protocol_parse_state_t parse_state;     // 当前解析状态
    uint8_t packet_idx;                     // 当前包内索引（用于负载接收）
    uint8_t payload_len;                    // 消息负载长度
    uint8_t checksum;                       // 校验和计算值
} protocol_status_t;
```


仿照mavlink解析函数风格，crc校验也每接收到一个字节就算一次(这个非必须，也可以最后再一次性算)。  
在protocol_frame_char_buffer函数的参数上，我舍弃了mavlink_frame_char_buffer的函数参数有两个mavlink_message_t和mavlink_status_t类型的做法，因为个人感觉有点繁琐，不太喜欢，所以函数参数是用的一个protocol_message_t类型和一个protocol_status_t类型。  
```
#include <stdint.h>
#include <stdbool.h>
#include <string.h>

/* ============================================
 * 协议常量定义
 * ============================================ */
#define PROTOCOL_HEADER     0xAA    // 帧头
#define PROTOCOL_MAX_LEN    255     // 最大负载长度

/* ============================================
 * 解析状态枚举 (对应 mavlink_parse_state_t)
 * ============================================ */
typedef enum {
    PROTOCOL_PARSE_STATE_IDLE = 0,          // 等待帧头
    PROTOCOL_PARSE_STATE_GOT_HEADER,        // 收到帧头，等待长度
    PROTOCOL_PARSE_STATE_GOT_LENGTH,        // 收到长度，接收负载中
    PROTOCOL_PARSE_STATE_GOT_PAYLOAD,       // 负载收完，等待校验
} protocol_parse_state_t;

/* ============================================
 * 解析状态结构体 (对应 mavlink_status_t)
 * ============================================ */
typedef struct {
    protocol_parse_state_t parse_state;     // 当前解析状态
    uint8_t packet_idx;                     // 当前包内索引（用于负载接收）
    uint8_t payload_len;                    // 消息负载长度
    uint8_t checksum;                       // 校验和计算值
} protocol_status_t;

/* ============================================
 * 消息结构体 (对应 mavlink_message_t)
 * ============================================ */
typedef struct {
    uint8_t payload_len;                    // 负载长度
    uint8_t payload[PROTOCOL_MAX_LEN];      // 负载数据
} protocol_message_t;

/* ============================================
 * 核心解析函数 (对应 mavlink_frame_char_buffer)
 * ============================================ */
/**
 * @brief  单字节解析状态机
 * @param  r_status:  解析状态上下文（需保持跨调用）
 * @param  r_message: 输出参数，完整消息包（仅当返回true时有效）
 * @param  c:         当前接收的字节
 * @retval true: 解析完成一帧，false: 继续等待
 */
bool protocol_frame_char_buffer(protocol_status_t *r_status,
                                protocol_message_t *r_message,
                                uint8_t c)
{
    bool msg_received = false;

    switch (r_status->parse_state) {
        
        /* --------------------------------------------
         * 状态0: 等待帧头
         * -------------------------------------------- */
        case PROTOCOL_PARSE_STATE_IDLE:
            if (c == PROTOCOL_HEADER) {
                r_status->parse_state = PROTOCOL_PARSE_STATE_GOT_HEADER;
                r_status->checksum = PROTOCOL_HEADER;
            }
            break;

        /* --------------------------------------------
         * 状态1: 收到帧头，等待长度字节
         * -------------------------------------------- */
        case PROTOCOL_PARSE_STATE_GOT_HEADER:
            if (c > PROTOCOL_MAX_LEN) {
                // 长度非法，重置
                r_status->parse_state = PROTOCOL_PARSE_STATE_IDLE;
            } else {
                r_status->payload_len = c;
                r_status->packet_idx = 0;
                r_status->checksum += c;
                r_status->parse_state = PROTOCOL_PARSE_STATE_GOT_LENGTH;
                
                // 长度为0时直接跳转到校验
                if (r_status->payload_len == 0) {
                    r_status->parse_state = PROTOCOL_PARSE_STATE_GOT_PAYLOAD;
                }
            }
            break;

        /* --------------------------------------------
         * 状态2: 接收负载数据
         * -------------------------------------------- */
        case PROTOCOL_PARSE_STATE_GOT_LENGTH:
            // 存储负载字节
            r_message->payload[r_status->packet_idx] = c;
            r_status->checksum += c;
            r_status->packet_idx++;

            // 检查是否收完
            if (r_status->packet_idx >= r_status->payload_len) {
                r_status->parse_state = PROTOCOL_PARSE_STATE_GOT_PAYLOAD;
            }
            break;

        /* --------------------------------------------
         * 状态3: 等待校验字节
         * -------------------------------------------- */
        case PROTOCOL_PARSE_STATE_GOT_PAYLOAD:
            // 验证校验和
            if (c == (uint8_t)(r_status->checksum & 0xFF)) {
                r_message->payload_len = r_status->payload_len;
                msg_received = true;
            }
            // 无论成败，重置状态机
            r_status->parse_state = PROTOCOL_PARSE_STATE_IDLE;
            break;

        default:
            r_status->parse_state = PROTOCOL_PARSE_STATE_IDLE;
            break;
    }

    return msg_received;
}

/* ============================================
 * 辅助函数：初始化解析器 (对应 mavlink_reset_channel_status)
 * ============================================ */
void protocol_reset_channel_status(protocol_status_t *r_status)
{
    memset(r_status, 0, sizeof(protocol_status_t));
    r_status->parse_state = PROTOCOL_PARSE_STATE_IDLE;
}

/* ============================================
 * 辅助函数：计算消息校验和
 * ============================================ */
uint8_t protocol_calculate_checksum(const protocol_message_t *msg)
{
    uint8_t checksum = PROTOCOL_HEADER + msg->payload_len;
    for (uint16_t i = 0; i < msg->payload_len; i++) {
        checksum += msg->payload[i];
    }
    return checksum;
}

/* ============================================
 * 辅助函数：打包消息到缓冲区 (对应 mavlink_msg_to_send_buffer)
 * ============================================ */
uint16_t protocol_msg_to_send_buffer(uint8_t *buf, const protocol_message_t *msg)
{
    uint16_t i = 0;
    
    buf[i++] = PROTOCOL_HEADER;             // 帧头
    buf[i++] = msg->payload_len;              // 长度
    
    // 负载
    memcpy(&buf[i], msg->payload, msg->payload_len);
    i += msg->payload_len;
    
    buf[i++] = protocol_calculate_checksum(msg);  // 校验
    
    return i;  // 返回总长度
}

/* ============================================
 * 使用示例
 * ============================================ */
#include <stdio.h>

int main(void)
{
    protocol_status_t status;
    protocol_message_t rx_msg;
    
    // 构造测试帧: 0xAA 0x04 0x01 0x02 0x03 0x04 0xB8
    uint8_t tx_buf[16];
    protocol_message_t tx_msg = {
        .payload_len = 4,
        .payload = {0x01, 0x02, 0x03, 0x04}
    };
    
    uint16_t frame_len = protocol_msg_to_send_buffer(tx_buf, &tx_msg);
    
    printf("发送帧 (%d bytes): ", frame_len);
    for (uint16_t i = 0; i < frame_len; i++) {
        printf("%02X ", tx_buf[i]);
    }
    printf("\n\n开始解析...\n");

    // 初始化解析器
    protocol_reset_channel_status(&status);

    // 逐字节解析
    for (uint16_t i = 0; i < frame_len; i++) {
        printf("接收: 0x%02X (state=%d) -> ", tx_buf[i], status.parse_state);
        
        if (protocol_frame_char_buffer(&status, &rx_msg, tx_buf[i])) {
            printf("✓ 帧完成! len=%d, payload=[", rx_msg.payload_len);
            for (uint16_t j = 0; j < rx_msg.payload_len; j++) {
                printf("%02X%s", rx_msg.payload[j], 
                       j < rx_msg.payload_len - 1 ? " " : "");
            }
            printf("]\n");
        } else {
            printf("继续...\n");
        }
    }

    return 0;
}
```

上述代码在一些关键函数或变量名称上模仿了mavlink解析部分里面的函数和变量名称，对应如下  
 | MAVLink 风格名称                      | 对应 MAVLink 原型                    | 功能|
| --------------------------------- | -------------------------------- |-------|
| `protocol_parse_state_t`          | `mavlink_parse_state_t`          | 解析状态枚举 |
| `protocol_status_t`               | `mavlink_status_t`               | 状态结构体，包含解析状态枚举和计数变量 |
| `protocol_message_t`              | `mavlink_message_t`              | 消息结构体 |
| `protocol_frame_char_buffer()`    | `mavlink_frame_char_buffer()`    | 解析函数 | 

再说一下核心点，一个解析状态枚举，一个计数变量，一个消息结构体(可选)


下面再结合几个实际应用的例子看一下逐字节状态机方式的串口解析  
### 4.2 UBX协议   

UBX 协议是瑞士 u-blox 公司为其 GNSS（全球导航卫星系统）接收器设计的一种专有二进制通信协议，用于接收器与上位主机之间的数据交互。

```
+--------+--------+--------+--------+---------+---------+-----------+------+------+
| SYNC1  | SYNC2  | CLASS  |   ID   | LEN_L   | LEN_H   | PAYLOAD   | CK_A | CK_B |
| 0xB5   | 0x62   | 1 byte | 1 byte | 1 byte  | 1 byte  | LEN bytes | 1B   | 1B   |
+--------+--------+--------+--------+---------+---------+-----------+------+------+
```
字段含义：

    SYNC1 = 0xB5
    SYNC2 = 0x62
    CLASS：消息类别
    ID：类别下的具体消息号
    LEN：小端 16 位 payload 长度
    PAYLOAD：可变长载荷
    CK_A / CK_B：校验和


下面是PX4的UBX GPS驱动代码  
实现方式就是 逐字节输入 + 状态机推进 + 按长度收 payload + 最后校验 CK_A/CK_B  

https://github.com/PX4/PX4-GPSDrivers/blob/main/src/ubx.h#L968  
```
/* Decoder state */
typedef enum {
	UBX_DECODE_SYNC1 = 0,
	UBX_DECODE_SYNC2,
	UBX_DECODE_CLASS,
	UBX_DECODE_ID,
	UBX_DECODE_LENGTH1,
	UBX_DECODE_LENGTH2,
	UBX_DECODE_PAYLOAD,
	UBX_DECODE_CHKSUM1,
	UBX_DECODE_CHKSUM2,
} ubx_decode_state_t;
```

https://github.com/PX4/PX4-GPSDrivers/blob/main/src/ubx.cpp#L1455
```
int	// 返回值语义：
	// 0 = 还在解析中 / 当前字节未形成完整可处理消息
	// 1 = 一条普通消息已完整处理
	// 2 = 一条卫星信息消息已完整处理
GPSDriverUBX::parseChar(const uint8_t b)
{
	int ret = 0;	// 默认返回 0，表示“还在解码”或“当前没有完成有效消息”

	// ------------------------------------------------------------
	// 先尝试把当前字节交给 RTCM 解析器
	// ------------------------------------------------------------
	// 说明当前输入流里可能混有 RTCM 差分数据，不只是 UBX。
	// 如果启用了 RTCM 解析器，就优先喂给它。
	if (_rtcm_parsing) {
		// addByte(b) 返回 true 表示：一条完整 RTCM 消息已经收齐
		if (_rtcm_parsing->addByte(b)) {
			// 处理完整的 RTCM 消息
			gotRTCMMessage(_rtcm_parsing->message(), _rtcm_parsing->messageLength());

			// 收到一条 RTCM 后，重置 UBX 解码状态机，避免状态混乱
			decodeInit();

			// 同时重置 RTCM 解析器，为下一条 RTCM 做准备
			_rtcm_parsing->reset();

			// 注意这里直接返回 ret（当前仍为 0）
			// 因为这个函数的返回值定义主要针对 UBX 消息处理结果
			return ret;
		}
	}

	// ------------------------------------------------------------
	// UBX 协议状态机：一次处理一个字节
	// ------------------------------------------------------------
	switch (_decode_state) {

	/* ============================================================
	 * 状态 1：等待 UBX 第一个同步字节 Sync1
	 * UBX 标准帧头通常是 0xB5 0x62
	 * 这里在等待第一个字节 0xB5
	 * ============================================================ */
	case UBX_DECODE_SYNC1:
		if (b == UBX_SYNC1) {	// 找到了第一个同步字节，下一步等待 Sync2
			UBX_TRACE_PARSER("A");
			_decode_state = UBX_DECODE_SYNC2;
		}

		// 如果不是 Sync1，则继续忽略，保持在本状态
		break;

	/* ============================================================
	 * 状态 2：等待 UBX 第二个同步字节 Sync2
	 * 这里通常等待 0x62
	 * ============================================================ */
	case UBX_DECODE_SYNC2:
		if (b == UBX_SYNC2) {	// Sync1 后面紧跟 Sync2，说明帧头匹配成功
			UBX_TRACE_PARSER("B");
			_decode_state = UBX_DECODE_CLASS;

		} else {		// Sync1 后面不是 Sync2，说明这不是有效 UBX 帧头
			// 重置状态机，重新开始找新帧
			decodeInit();
		}

		break;

	/* ============================================================
	 * 状态 3：读取消息 Class 字节
	 * UBX 消息类型由 Class + ID 共同决定
	 * ============================================================ */
	case UBX_DECODE_CLASS:
		UBX_TRACE_PARSER("C");

		// UBX 校验包含：Class、ID、Length、Payload
		// 不包含 Sync 字节，也不包含最后两个 Checksum 字节
		addByteToChecksum(b);

		// 先把 Class 放到 _rx_msg 低 8 位
		_rx_msg = b;

		// 下一步读取 ID
		_decode_state = UBX_DECODE_ID;
		break;

	/* ============================================================
	 * 状态 4：读取消息 ID 字节
	 * 组合成完整消息类型 _rx_msg
	 * ============================================================ */
	case UBX_DECODE_ID:
		UBX_TRACE_PARSER("D");

		// ID 字节也参与校验
		addByteToChecksum(b);

		// 把 ID 放到 _rx_msg 高 8 位
		// 最终 _rx_msg 一般形成一个 16 位消息标识
		_rx_msg |= b << 8;

		// 下一步读取 payload 长度低字节
		_decode_state = UBX_DECODE_LENGTH1;
		break;

	/* ============================================================
	 * 状态 5：读取 payload 长度低字节
	 * UBX payload 长度是 2 字节，小端序
	 * ============================================================ */
	case UBX_DECODE_LENGTH1:
		UBX_TRACE_PARSER("E");

		// 长度字段参与校验
		addByteToChecksum(b);

		// 先保存低字节
		_rx_payload_length = b;

		// 下一步读取长度高字节
		_decode_state = UBX_DECODE_LENGTH2;
		break;

	/* ============================================================
	 * 状态 6：读取 payload 长度高字节
	 * 拼出完整 payload 长度，然后初始化 payload 接收
	 * ============================================================ */
	case UBX_DECODE_LENGTH2:
		UBX_TRACE_PARSER("F");

		// 长度高字节同样参与校验
		addByteToChecksum(b);

		// 拼接成完整 payload 长度（小端）
		_rx_payload_length |= b << 8;

		// 初始化 payload 接收环境：
		// 可能会做长度合法性检查、缓冲区准备、消息类型判断等
		if (payloadRxInit() != 0) {
			// 初始化失败，说明该消息无法处理或长度不合法
			// 直接丢弃当前消息，重置状态机
			decodeInit();

		} else {
			// 初始化成功：
			// 如果 payload 长度 > 0，则进入 payload 接收状态
			// 如果长度 == 0，则直接进入校验字节接收状态
			_decode_state = (_rx_payload_length > 0) ? UBX_DECODE_PAYLOAD : UBX_DECODE_CHKSUM1;
		}

		break;

	/* ============================================================
	 * 状态 7：接收 payload 内容
	 * 每次处理一个 payload 字节
	 * ============================================================ */
	case UBX_DECODE_PAYLOAD:
		UBX_TRACE_PARSER(".");

		// payload 中每个字节都参与 UBX checksum
		addByteToChecksum(b);

		// 根据不同消息类型，走不同的 payload 接收逻辑
		// 某些消息（比如卫星信息、版本信息）可能有特殊格式，
		// 因此使用专门的接收函数
		switch (_rx_msg) {
		case UBX_MSG_NAV_SAT:
			ret = payloadRxAddNavSat(b);	// 添加一个 NAV-SAT 的 payload 字节
			break;

		case UBX_MSG_NAV_SVINFO:
			ret = payloadRxAddNavSvinfo(b);	// 添加一个 NAV-SVINFO 的 payload 字节
			break;

		case UBX_MSG_MON_VER:
			ret = payloadRxAddMonVer(b);	// 添加一个 MON-VER 的 payload 字节
			break;

		default:
			ret = payloadRxAdd(b);		// 通用 payload 字节接收
			break;
		}

		// payload 接收函数返回值语义通常是：
		// ret < 0 : 出错 / 不处理该 payload，丢弃整帧
		// ret = 0 : payload 还没收完，继续接收
		// ret > 0 : payload 已经完整接收完毕，下一步收校验

		if (ret < 0) {
			// payload 接收失败，说明这条消息不能继续处理
			// 丢弃并重置状态机
			decodeInit();

		} else if (ret > 0) {
			// payload 已完整接收，下一步开始接收 checksum 第一个字节
			_decode_state = UBX_DECODE_CHKSUM1;

		} else {
			// ret == 0，说明 payload 还没收完
			// 保持在 UBX_DECODE_PAYLOAD 状态，继续接收后续字节
		}

		// 注意：这里即便 payload 刚好收完，也不能把 ret 直接返回给上层
		// 因为还没有验证 checksum，消息还不能算真正有效。
		ret = 0;
		break;

	/* ============================================================
	 * 状态 8：接收第一个校验字节 CK_A
	 * ============================================================ */
	case UBX_DECODE_CHKSUM1:
		// 将收到的字节和计算得到的 _rx_ck_a 比较
		if (_rx_ck_a != b) {
			// 第一个校验字节不匹配，整帧无效
			UBX_DEBUG("ubx checksum err");
			decodeInit();

		} else {
			// CK_A 正确，继续接收第二个校验字节 CK_B
			_decode_state = UBX_DECODE_CHKSUM2;
		}

		break;

	/* ============================================================
	 * 状态 9：接收第二个校验字节 CK_B
	 * 如果也正确，则整条 UBX 消息有效，进行最终处理
	 * ============================================================ */
	case UBX_DECODE_CHKSUM2:
		// 检查第二个校验字节
		if (_rx_ck_b != b) {
			// 第二个校验字节错误，消息作废
			UBX_DEBUG("ubx checksum err");

		} else {
			// 两个校验字节都正确，说明一整条 UBX 消息已经完整且有效
			// 在这里做最终 payload 处理，并返回处理结果（1 或 2）
			ret = payloadRxDone();

			// 如果启用了 RTCM 解析器，也把它重置一下
			// 避免其内部状态残留影响后续解析
			if (_rtcm_parsing) {
				_rtcm_parsing->reset();
			}
		}

		// 无论 checksum 成功还是失败，当前这条消息都已经结束
		// 重置状态机，准备寻找下一条消息
		decodeInit();
		break;

	default:
		// 理论上不会走到这里；若出现未知状态，则静默忽略
		break;
	}

	// 返回处理结果：
	// 0 = 还在解码 / 当前无完整消息
	// 1 = 普通消息处理完成
	// 2 = 卫星信息消息处理完成
	return ret;
}
```



payload部分的计数是有的  
https://github.com/PX4/PX4-GPSDrivers/blob/main/src/ubx.cpp#L1896  
```
/**
 * Add payload rx byte
 */
int	// -1 = error, 0 = ok, 1 = payload completed
GPSDriverUBX::payloadRxAdd(const uint8_t b)
{
	int ret = 0;
	uint8_t *p_buf = (uint8_t *)&_buf;

	p_buf[_rx_payload_index] = b;

	if (++_rx_payload_index >= _rx_payload_length) {
		ret = 1;	// payload received completely
	}

	return ret;
}
```


### 4.3 TFmini

PX4 里的TFmini协议解析代码，对应的是 Benewake 最早期的 TFmini（经典款 / 非 Plus 版）串口输出协议，不是TFmini-Plus / TFmini-S的，这个需要注意一下，但如果去做TFmini-Plus / TFmini-S的串口数据解析，核心原理是一样的。  
https://github.com/SeeedDocument/Grove-TF_Mini_LiDAR/blob/master/res/DE-LiDAR%20TFmini%20Datasheet-V1.7-EN.pdf  
![输入图片说明](picture/2026-04-12%2023-32-24%E5%B1%8F%E5%B9%95%E6%88%AA%E5%9B%BE.png)  
https://www.dfrobot.com.cn/images/upload/File/20180306180254ib88nj.pdf  
![输入图片说明](picture/2026-04-13%2007-47-40%E5%B1%8F%E5%B9%95%E6%88%AA%E5%9B%BE.png)  
    TFmini 串口输出协议帧格式为固定 9 字节：

格式如下：

| 字节序号 | 字段名 | 长度 | 含义 |
|---|---:|---:|---|
| Byte 0 | Header1 | 1 | 帧头，固定为 `0x59`（ASCII `'Y'`） |
| Byte 1 | Header2 | 1 | 帧头，固定为 `0x59`（ASCII `'Y'`） |
| Byte 2 | Dist_L | 1 | 距离低字节 |
| Byte 3 | Dist_H | 1 | 距离高字节 |
| Byte 4 | Strength_L | 1 | 信号强度低字节 |
| Byte 5 | Strength_H | 1 | 信号强度高字节 |
| Byte 6 | Reserved | 1 | 保留字节 |
| Byte 7 | Quality / Original signal quality | 1 | 质量/模式相关字节 |
| Byte 8 | Checksum | 1 | 校验和 |


    其中帧头固定为 0x59 0x59；距离和信号强度均为 16 位小端数据；校验和为前 8 个字节累加和的低 8 位。
    距离值计算公式为：

    Distance = Dist_L + (Dist_H << 8)

    在 PX4 驱动中进一步换算为米：

    distance_m = Distance / 100.0




下面是PX4中对TFmini的消息帧的解析代码，也是典型的逐字节状态机型。它协议帧里面每个部分都是单字节，所以不用像mavlink那样对payload部分设置一个计数变量。    
https://github.com/PX4/PX4-Autopilot/blob/main/src/drivers/distance_sensor/tfmini/tfmini_parser.cpp  
```
#include "tfmini_parser.h"
#include <string.h>
#include <stdlib.h>

// #define TFMINI_DEBUG

#ifdef TFMINI_DEBUG
#include <stdio.h>

const char *parser_state[] = {
	"0_UNSYNC",
	"1_SYNC_1",
	"2_SYNC_2",
	"3_GOT_DIST_L",
	"4_GOT_DIST_H",
	"5_GOT_STRENGTH_L",
	"6_GOT_STRENGTH_H",
	"7_GOT_PRESERVED",
	"8_GOT_QUALITY",
	"9_GOT_CHECKSUM"
};
#endif

int tfmini_parse(char c, char *parserbuf, unsigned *parserbuf_index, TFMINI_PARSE_STATE *state, float *dist)
{
	int ret = -1;
	//char *end;

	switch (*state) {
	case TFMINI_PARSE_STATE::STATE6_GOT_CHECKSUM:
		if (c == 'Y') {
			*state = TFMINI_PARSE_STATE::STATE1_SYNC_1;
			parserbuf[*parserbuf_index] = c;
			(*parserbuf_index)++;

		} else {
			*state = TFMINI_PARSE_STATE::STATE0_UNSYNC;
		}

		break;

	case TFMINI_PARSE_STATE::STATE0_UNSYNC:
		if (c == 'Y') {
			*state = TFMINI_PARSE_STATE::STATE1_SYNC_1;
			parserbuf[*parserbuf_index] = c;
			(*parserbuf_index)++;
		}

		break;

	case TFMINI_PARSE_STATE::STATE1_SYNC_1:
		if (c == 'Y') {
			*state = TFMINI_PARSE_STATE::STATE1_SYNC_2;
			parserbuf[*parserbuf_index] = c;
			(*parserbuf_index)++;

		} else {
			*state = TFMINI_PARSE_STATE::STATE0_UNSYNC;
			*parserbuf_index = 0;
		}

		break;

	case TFMINI_PARSE_STATE::STATE1_SYNC_2:
		*state = TFMINI_PARSE_STATE::STATE2_GOT_DIST_L;
		parserbuf[*parserbuf_index] = c;
		(*parserbuf_index)++;

		break;

	case TFMINI_PARSE_STATE::STATE2_GOT_DIST_L:
		*state = TFMINI_PARSE_STATE::STATE2_GOT_DIST_H;
		parserbuf[*parserbuf_index] = c;
		(*parserbuf_index)++;

		break;

	case TFMINI_PARSE_STATE::STATE2_GOT_DIST_H:
		*state = TFMINI_PARSE_STATE::STATE3_GOT_STRENGTH_L;
		parserbuf[*parserbuf_index] = c;
		(*parserbuf_index)++;

		break;

	case TFMINI_PARSE_STATE::STATE3_GOT_STRENGTH_L:
		*state = TFMINI_PARSE_STATE::STATE3_GOT_STRENGTH_H;
		parserbuf[*parserbuf_index] = c;
		(*parserbuf_index)++;

		break;

	case TFMINI_PARSE_STATE::STATE3_GOT_STRENGTH_H:
		*state = TFMINI_PARSE_STATE::STATE4_GOT_RESERVED;
		parserbuf[*parserbuf_index] = c;
		(*parserbuf_index)++;

		break;

	case TFMINI_PARSE_STATE::STATE4_GOT_RESERVED:
		*state = TFMINI_PARSE_STATE::STATE5_GOT_QUALITY;
		parserbuf[*parserbuf_index] = c;
		(*parserbuf_index)++;

		break;

	case TFMINI_PARSE_STATE::STATE5_GOT_QUALITY:
		// Find the checksum
		unsigned char cksm = 0;

		for (int i = 0; i < 8; i++) {
			cksm += parserbuf[i];
		}

		if (c == cksm) {
			parserbuf[*parserbuf_index] = '\0';
			unsigned int t1 = parserbuf[2];
			unsigned int t2 = parserbuf[3];
			t2 <<= 8;
			t2 += t1;

			if (t2 < 0xFFFFu) {
				*dist = ((float)t2) / 100;
			}

			*state = TFMINI_PARSE_STATE::STATE6_GOT_CHECKSUM;
			*parserbuf_index = 0;
			ret = 0;

		} else {
			*state = TFMINI_PARSE_STATE::STATE0_UNSYNC;
			*parserbuf_index = 0;
		}

		break;
	}

#ifdef TFMINI_DEBUG
	printf("state: TFMINI_PARSE_STATE%s\n", parser_state[*state]);
#endif

	return ret;
}
```

### 4.4 G1吊舱  

这是G1吊舱的串口协议解析代码，也是典型的字节状态机，负载部分也是有一个计数变量的，len。    
https://wiki.amovlab.com/public/gimbalwiki/G1/doc/SerialAPIs.html  
![输入图片说明](picture/2026-04-13%2015-38-14%E5%B1%8F%E5%B9%95%E6%88%AA%E5%9B%BE.png)  

https://gitee.com/amovlab/gimbal-sdk/blob/master/include/gimbal/include/gimbal_parser.h  
```
  enum {
    STATE_WAIT,
    STATE_GOT_VERSION,
    STATE_GOT_LENGTH,
    STATE_GOT_CMD,
    STATE_CHEACK_HEAD,
    STATE_GOT_DATA
  } state;



  /*
   * Parses next character in a stream.
   * Returns 1 if command successfully parsed, 0 otherwise.
   * Calls  onParseError() in case of errors
   */
  inline uint8_t process_char(uint8_t c) {
    switch (state) {
    case STATE_WAIT:
      if (GIMBAL_HEAD == c) {

        in_cmd.init(c); // got command id
        state = STATE_GOT_VERSION;
      } else {
        // onParseError();
        // printf("onParseError STATE_WAIT:%d, %x\n", state, c);
      }
      break;
    case STATE_GOT_VERSION:

      if (GIMBAL_VERSION == c) {
        in_cmd.version = c;
        state = STATE_GOT_LENGTH;
      } else {
        state = STATE_WAIT;
      }
      break;

    case STATE_GOT_LENGTH:
      if (c < GIMBAL_CMD_MAX_BYTES) {
        len = c + 4;
        state = STATE_GOT_CMD;
      } else {
        state = STATE_WAIT;
      }
      break;
    case STATE_GOT_CMD:
      if (GIMBAL_IMU_AND_ROTOR_ANGLE == c) {
        in_cmd.cmd = c;
        state = STATE_CHEACK_HEAD;
      } else {
        state = STATE_WAIT;
      }
      break;
    case STATE_CHEACK_HEAD:
      if ((in_cmd.version + len + in_cmd.cmd - 4) == c) {
        state = STATE_GOT_DATA;
      } else {
        state = STATE_WAIT;
      }
      break;
    case STATE_GOT_DATA:
      in_cmd.data[in_cmd.len++] = c;
      len--;
      if (0 == len) {
        state = STATE_WAIT;
        checksum = SerialCommand::data_checksum(in_cmd.data, in_cmd.len - 4);
        memcpy(&checkcrc32, &in_cmd.data[in_cmd.len - 4], 4);

        if (checksum == checkcrc32) {
          return 1;
        } else {
          onParseError();
        }
      }

      break;
    }
    return 0;
  }
```



## 5 字节状态机和缓冲区扫描  

在串口通信和底层网络协议开发中，协议解析方法可以宏观地分为逐字节状态机型和缓冲区扫描型两大主流阵营。
前面基于mavlink介绍了逐字节状态机的解析方法。


串口通信是字节流，主要保证每个字节有序准确地送到，所以不会出现乱序错误的问题，但是容易出现粘包和分包的问题。  

TCP和串口一样，也是字节流。TCP 和串口本质上都像“连续字节流”，应用层必须自己解决消息边界，因此会遇到粘包、分包问题；UDP 是“报文”传输，天然保留边界，通常不会有 TCP 式粘包/分包，不需要像 串口/TCP 那样处理粘包和分包问题，但会面临丢包、乱序、重复的问题。

我自己之前做过的一些串口通信和UDP通信的项目里，也确实是这样。串口通信时非常容易粘包分包，而UDP通信时则很少，现在清楚这是它们底层原理决定的。   

曾经刚开始写串口通信时，为了应对粘包和分包的问题，把解析逻辑写得异常复杂，如下图所示。但依旧做不到说百分之百不丢帧，因为从逻辑上就没有把所有情况考虑全面。
![输入图片说明](picture/2026-04-07%2019-31-51%E5%B1%8F%E5%B9%95%E6%88%AA%E5%9B%BE.png)    
因为我是盯着处理缓冲区去了，而因为粘包分包，缓冲区的情况多种多样，导致弄得逻辑复杂。而在字节层面则不会，字节只有那么多种状态。   

因为串口是字节流，那么这种基于字节状态机的解析就天然适合这种，天然可以解决粘包和分包的问题。  

所以写串口通信的解析时，我个人还是优先推荐字节状态机的方式。

如果不依字节状态机处理也是可以的，用扫描缓冲区的方法，那么除了缓冲区外我们还需要一个队列或者环形队列。
有了队列/环形队列，就不会这么被动，把对缓冲区的处理改为对队列的处理，这样分包就好处理了，粘包也好处理了。对于分包，那就等凑够了一帧再解析，对于粘包，那就先取一帧进行解析，一帧一帧来。不必非得每次把缓冲区处理完，相当于有个独立于缓冲区的第三方缓冲区，普通队列也可以，但是环形队列会更好。  

和普通队列比，环形缓冲区（环形队列）最大的好处是不需要搬移数据。普通数组队列读完前面的数据后，要么整体前移，要么浪费空间。环形缓冲区天然解决了这个问题——读写指针追着跑就行。
对嵌入式场景来说还有一个关键优势：内存在编译期就确定了，不需要动态分配。在资源紧张的MCU上，这一点非常重要。 

所以缓冲区扫描的方式处理得当，也是可以应对这种粘包分包现象的。  

定长的用这种缓冲区扫描就非常简单方便了，不用像我以前那样逻辑复杂地处理了。  
借用一个队列或者环形队列，就可以使得定长协议的解析逻辑变得十分简单，不用再一个劲处理缓冲区目前是什么情况，几个帧头，不管几个帧头我们都先处理一个，而不是一次要把缓冲区全部处理完。    
对于分包，那就等凑够了一帧再解析，对于粘包，那就先取一帧进行解析，一帧一帧来，所以这种缓冲区扫描的方式应对分包粘包其实也没有那么复杂。  
![输入图片说明](picture/2026-04-11%2012-44-31%E5%B1%8F%E5%B9%95%E6%88%AA%E5%9B%BE.png)  
如果是变长的协议，缓冲区扫描的解析逻辑也不复杂，如下图所示。  
![输入图片说明](picture/2026-04-11%2018-55-05%E5%B1%8F%E5%B9%95%E6%88%AA%E5%9B%BE.png)



虽然缓冲区扫描的方式也可以应对这种粘包分包，但是在单片机这种资源受限平台上，字节状态机一般是更合适些，目前我个人看到的一些串口的应用层协议解析也主要用的是字节状态机方法。   


还有一种出现概率比较低的情况，就是比如某个字节传错了或者漏了导致校验失败， 处理方式是，当前帧舍弃，下一个帧头开始，mavlink的解析函数里面也是这么处理的，出现CRC校验错误之后，会结束当前帧解析，并把状态机切回 IDLE 。   
这种传错或者传漏某个字节，我个人基本没有遇见过，我个人在开发串口通信时，是可以保证每个字节有序准确地送到的，这也是它字节流的意义，粘包分包是经常遇到的，这个一般是串口通信解析时面临的主要问题。

综上，本文先详细介绍了mavlin库，其中重点讲了mavlink库头文件结构和mavlink心跳包，然后从mavlink的解析函数切入，介绍了逐字节状态机的串口应用层协议解析方法，能够很好应对串口通信中的粘包和分包问题，同时也简单讨论了下缓冲区扫描的解析方法。  