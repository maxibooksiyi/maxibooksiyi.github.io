我们平常使用OrinNX时，其CPU频率默认不是最高的，而且是会根据具体情况进行变动的，默认是自动变频模式，我们在NX上跑一些CPU算力较高的程序时，可以把CPU频率提至最高，并设置为定频再进行使用。    

在OrinNX，我们可以在 /sys/devices/system/cpu/cpufreq/ 目录下看到policy0  policy4这两个文件，policy0对应CPU 1-4，policy4对应CPU 5-6(8G OrinNX)或CPU 5-8(16G OrinNX)

![输入图片说明](picture/gitee/c31914a2c7d0c70bc764.png "屏幕截图")

我们进入到policy0文件夹下，可以看到以下内容，有14个文件  
![输入图片说明](picture/gitee/573312278c10d3a1e123.png "屏幕截图")  
这14个文件的含义可以参考  
https://www.kernel.org/doc/html/v4.14/admin-guide/pm/cpufreq.html  
### affected_cpus
List of online CPUs belonging to this policy (i.e. sharing the hardware performance scaling interface represented by the policyX policy object).
### bios_limit
If the platform firmware (BIOS) tells the OS to apply an upper limit to CPU frequencies, that limit will be reported through this attribute (if present).

The existence of the limit may be a result of some (often unintentional) BIOS settings, restrictions coming from a service processor or another BIOS/HW-based mechanisms.

This does not cover ACPI thermal limitations which can be discovered through a generic thermal driver.

This attribute is not present if the scaling driver in use does not support it.

### cpuinfo_cur_freq
Current frequency of the CPUs belonging to this policy as obtained from the hardware (in KHz).

This is expected to be the frequency the hardware actually runs at. If that frequency cannot be determined, this attribute should not be present.

### cpuinfo_max_freq
Maximum possible operating frequency the CPUs belonging to this policy can run at (in kHz).
### cpuinfo_min_freq
Minimum possible operating frequency the CPUs belonging to this policy can run at (in kHz).
### cpuinfo_transition_latency
The time it takes to switch the CPUs belonging to this policy from one P-state to another, in nanoseconds.

If unknown or if known to be so high that the scaling driver does not work with the ondemand governor, -1 (CPUFREQ_ETERNAL) will be returned by reads from this attribute.

### related_cpus
List of all (online and offline) CPUs belonging to this policy.
### scaling_available_governors
List of CPUFreq scaling governors present in the kernel that can be attached to this policy or (if the intel_pstate scaling driver is in use) list of scaling algorithms provided by the driver that can be applied to this policy.

[Note that some governors are modular and it may be necessary to load a kernel module for the governor held by it to become available and be listed by this attribute.]

### scaling_cur_freq
Current frequency of all of the CPUs belonging to this policy (in kHz).

In the majority of cases, this is the frequency of the last P-state requested by the scaling driver from the hardware using the scaling interface provided by it, which may or may not reflect the frequency the CPU is actually running at (due to hardware design and other limitations).

Some architectures (e.g. x86) may attempt to provide information more precisely reflecting the current CPU frequency through this attribute, but that still may not be the exact current CPU frequency as seen by the hardware at the moment.

### scaling_driver
The scaling driver currently in use.
### scaling_governor
The scaling governor currently attached to this policy or (if the intel_pstate scaling driver is in use) the scaling algorithm provided by the driver that is currently applied to this policy.

This attribute is read-write and writing to it will cause a new scaling governor to be attached to this policy or a new scaling algorithm provided by the scaling driver to be applied to it (in the intel_pstate case), as indicated by the string written to this attribute (which must be one of the names listed by the scaling_available_governors attribute described above).

### scaling_max_freq
Maximum frequency the CPUs belonging to this policy are allowed to be running at (in kHz).

This attribute is read-write and writing a string representing an integer to it will cause a new limit to be set (it must not be lower than the value of the scaling_min_freq attribute).

### scaling_min_freq
Minimum frequency the CPUs belonging to this policy are allowed to be running at (in kHz).

This attribute is read-write and writing a string representing a non-negative integer to it will cause a new limit to be set (it must not be higher than the value of the scaling_max_freq attribute).

### scaling_setspeed
This attribute is functional only if the userspace scaling governor is attached to the given policy.

It returns the last frequency requested by the governor (in kHz) or can be written to in order to set a new frequency for the policy.


注意This attribute is functional only if the userspace scaling governor is attached to the given policy.这一句，也就是说如果要用scaling_setspeed设置CPU频率，scaling_governor需要在userspace这个模式下，而scaling_governor一般默认是schedutil。  

弄清楚这十四个文件的基本含义之后，我们首先可以通过下面两个命令查看所有CPU当前的频率  

```
sudo cat /sys/devices/system/cpu/cpufreq/policy0/scaling_cur_freq  
sudo cat /sys/devices/system/cpu/cpufreq/policy4/scaling_cur_freq
```

可以通过下面两个命令查看当前CPU的频率调整模式  
```
sudo cat /sys/devices/system/cpu/cpufreq/policy0/scaling_governor
sudo cat /sys/devices/system/cpu/cpufreq/policy4/scaling_governor
```

可以通过下面两个命令查看CPU支持哪些频率
```
sudo cat /sys/devices/system/cpu/cpufreq/policy0/scaling_available_frequencies
sudo cat /sys/devices/system/cpu/cpufreq/policy4/scaling_available_frequencies
```
![输入图片说明](picture/gitee/eaf5aea4651c689b7ae1.png "屏幕截图")

可以看到OrinNX上CPU频率可以设置为下面这些值，最高是1971200（KHz)
```
115200 192000 268800 345600 422400 499200 576000 652800 729600 806400 883200 960000 1036800 1113600 1190400 1267200 1344000 1420800 1497600 1574400 1651200 1728000 1804800 1881600 1958400 1971200 
```

我们还可以看一下当前限制的CPU最大频率和最小频率，会发现默认限制的最大频率不是可支持的最大频率1971200（KHz)    
```
sudo cat /sys/devices/system/cpu/cpufreq/policy0/scaling_min_freq  
sudo cat /sys/devices/system/cpu/cpufreq/policy0/scaling_max_freq
```
```
sudo cat /sys/devices/system/cpu/cpufreq/policy4/scaling_min_freq  
sudo cat /sys/devices/system/cpu/cpufreq/policy4/scaling_max_freq
```
![输入图片说明](picture/gitee/e63422160f57a31dac06.png "屏幕截图")  


可以通过下面两个命令把限制的最大频率改为1971200（KHz)，否则就算设置了scaling_setspeed为1971200（KHz)，scaling_governor也设置为了userspace，CPU频率也只能达到scaling_max_freq里的频率，也就是1497600（KHz），达不到1971200（KHz) ，同时说明一下，修改scaling_max_freq可以放在修改scaling_setspeed之前，也可以放在scaling_setspeed之后，都可以，但是不要漏掉修改scaling_setspeed为1971200（KHz)。scaling_min_freq可以改也可以不改，不影响最高频率的设置就行。     
```
echo 1971200 | sudo tee /sys/devices/system/cpu/cpufreq/policy0/scaling_max_freq
echo 1971200 | sudo tee /sys/devices/system/cpu/cpufreq/policy4/scaling_max_freq
```



我们要通过scaling_setspeed设置CPU频率为最大频率1971200（KHz)，那么需要先把scaling_governor设置为userspace这个模式，然后把scaling_setspeed改为1971200    

```
echo userspace | sudo tee /sys/devices/system/cpu/cpufreq/policy0/scaling_governor
echo 1971200 | sudo tee /sys/devices/system/cpu/cpufreq/policy0/scaling_setspeed
```

```
echo userspace | sudo tee /sys/devices/system/cpu/cpufreq/policy4/scaling_governor
echo 1971200 | sudo tee /sys/devices/system/cpu/cpufreq/policy4/scaling_setspeed
```

此时我们打开Jtop可以看到8G OrinNX的6个CPU都显示的userspace 2GHz，如果是16G OrinNX，效果也是相同的。    
![输入图片说明](picture/gitee/3ffc533f3a64feb45241.png "屏幕截图")

我们可以直接通过一个sh脚本一次性运行上面命令，这里以8G的OrinNX为例，把8G的OrinNX里的6个CPU频率都提升至最高。    
可以在OrinNX上新建一个sh脚本，内容如下(此脚本同样适用于16G的OrinNX，可以把16G OrinNX的8个CPU频率也全提至最高)    
```
# Set CPU frequency to maximum
sudo echo "***** Set CPU frequency to maximum *****"
sudo echo "- Previous frequency of cores 1 2 3 4"
sudo cat /sys/devices/system/cpu/cpufreq/policy0/scaling_cur_freq
sudo echo "- Previous CPU governor of cores 1 2 3 4"
sudo cat /sys/devices/system/cpu/cpufreq/policy0/scaling_governor
sudo echo

sudo echo "- Previous frequency of cores 5 6 "
sudo cat /sys/devices/system/cpu/cpufreq/policy4/scaling_cur_freq
sudo echo "- Previous CPU governor of cores 5 6 "
sudo cat /sys/devices/system/cpu/cpufreq/policy4/scaling_governor
sudo echo

sudo echo "- The list of available frequencies for cores 1 2 3 4 "
sudo cat /sys/devices/system/cpu/cpufreq/policy0/scaling_available_frequencies

sudo echo "- The list of available frequencies for 5 6 "
sudo cat /sys/devices/system/cpu/cpufreq/policy4/scaling_available_frequencies

sudo echo userspace > /sys/devices/system/cpu/cpufreq/policy0/scaling_governor
sudo echo 1971200 > /sys/devices/system/cpu/cpufreq/policy0/scaling_setspeed
sudo echo 115200 > /sys/devices/system/cpu/cpufreq/policy0/scaling_min_freq
sudo echo 1971200 > /sys/devices/system/cpu/cpufreq/policy0/scaling_max_freq

sudo echo userspace > /sys/devices/system/cpu/cpufreq/policy4/scaling_governor
sudo echo 1971200 > /sys/devices/system/cpu/cpufreq/policy4/scaling_setspeed
sudo echo 115200 > /sys/devices/system/cpu/cpufreq/policy4/scaling_min_freq
sudo echo 1971200 > /sys/devices/system/cpu/cpufreq/policy4/scaling_max_freq

sudo echo
sudo echo "- Changed frequency of cores 1 2 3 4"
sudo cat /sys/devices/system/cpu/cpufreq/policy0/scaling_cur_freq
sudo echo "- Changed CPU governor of cores 1 2 3 4"
sudo cat /sys/devices/system/cpu/cpufreq/policy0/scaling_governor

sudo echo "- Changed frequency of cores 5 6 "
sudo cat /sys/devices/system/cpu/cpufreq/policy4/scaling_cur_freq
sudo echo "- Changed CPU governor of cores 5 6 "
sudo cat /sys/devices/system/cpu/cpufreq/policy4/scaling_governor



```
通过sudo sh ***.sh命令运行此脚本，终端打印如图下所示  
![输入图片说明](picture/gitee/ea1f6849a44d22d50179.png "屏幕截图")

这些设置CPU频率的操作在RK3588上以及普通Ubuntu笔记本上都可以使用，只是对应的CPU核数和频率可能不一样，但是设置的操作步骤是一样的。  


同时，Jetson 开发板使用一种叫做 DVFS （Dynamic voltage and frequency scaling ）的技术，根据需要调整各个处理器的电压/功率，并将他们的运行功率/频率限制在当前性能模式设定的最大值之下。而使用 jetson_clocks 可以取消DVFS的动态调整，并将各处理器的频率强行设定为当前性能模式下的最大值。（此段参考自 https://blog.csdn.net/qq_44998513/article/details/131700777 ）

所以运行完上述命令或脚本后，我们也可以再多运行一个命令  
```
sudo jetson_clocks
```
