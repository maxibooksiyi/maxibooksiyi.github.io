# xavier NX CPU GPU跑满测试方法
## CPU跑满
安装stress工具
```
sudo apt-get install stress
```
运行下面命令，可以使得6核CPU跑满，-c是指CPU，6是指6核，具体几核可以打开jtop查看。如用于其他jetson板卡，根据具体CPU核数更改下面命令即可。
```
stress -c 6
```

## GPU跑满
源码编译jetson-gpu-burn工具
```
git clone https://github.com/anseeto/jetson-gpu-burn.git
cd jetson-gpu-burn
make
```
在jetson-gpu-burn文件夹终端下，运行下面命令，可以使得GPU跑满
```
while true;do ./gpu_burn ;done
```

通过jtop可以查看CPU与GPU是否跑满，并擦看板卡温度情况。
![输入图片说明](picture/gitee/02ce009fc05185a98d62.png "屏幕截图")

如果没有jtop，按照如下步骤安装
安装 pip3
```
sudo apt install python3-pip
```
安装jtop
```
sudo -H pip3 install -U jetson-stats
```
运行jtop服务
```
sudo systemctl restart jetson_stats.service
```
重启系统
```
reboot
```
此时jtop已经安装在系统中，使用以下命令，启用jtop
```
jtop
```