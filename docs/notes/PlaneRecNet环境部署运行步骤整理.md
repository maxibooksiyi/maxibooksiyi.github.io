PlaneRecNet环境部署运行步骤整理

因为需要CUDA,所以选择在OrinNX上运行
我的这个OrinNX对应的jetpack版本和python版本如下，这个会影响到后面安装torch和torchvision的版本。以及anaconda创建虚拟环境时候对应的Python版本。
![输入图片说明](picture/gitee/b51787070f0f6c20b6a7.png "屏幕截图")


先装anaconda
先去anaconda官网下对应的sh文件，OrinNX是arm平台，对应选择红框所示的。
https://www.anaconda.com/download#downloads
![输入图片说明](picture/gitee/974df9525432b77c4371.png "屏幕截图")

下下来后把这个文件拷贝到OrinNX上，并赋予权限
```
chmod +x Anaconda*.sh
```
然后运行下面命令开始执行这个脚本安装anaconda，中途可能要你确认安装路径之类的

```
./Anaconda*.sh
```
装完后
打开一个终端运行下面命令，如果显示了 Conda 的版本号，则表示安装成功。

```
source ~/.bashrc
conda --version
```



基于anaconda创建虚拟环境

```
conda create -n PlaneRecNet1 python=3.8
```
激活进入对应虚拟环境，注意后面python相关的环境组件安装需要在这个虚拟环境内进行,以及运行对应PlaneRecNet的脚本时

```
conda activate PlaneRecNet1
```


下PlaneRecNet

```
git clone https://gitee.com/maxibooksiyi/PlaneRecNet
cd PlaneRecNet
```


装环境
首先装PlaneRecNet指定的一些东西
运行PlaneRecNet的readme里所说的

```
conda env create -f environment.yml
```
运行完这个，其实还是有一些包没有装的，因为现在直接运行`python3 simple_inference.py --config=PlaneRecNet_101_config --trained_model=weights/PlaneRecNet_101_9_125000.pth --image=data/example_nyu.jpg`这个命令还跑不起来。会出现缺包的情况，主要是缺pytorch。其他缺的一些如cv2等等的百度下就能一条命令解决了。

装pytorch，装pytorch其实就是装pytorch和torchversion
参照这篇博客即可：https://blog.csdn.net/hhhhhhhhhhwwwwwwwwww/article/details/128031135
![输入图片说明](picture/gitee/c0ba8566641ca175d325.png "屏幕截图")
因为我的OrinNX是jetpack5.1.1和python3.8，所以下的torch-2.0.0+nv23.05-cp38-cp38-linux_aarch64.whl
把对应版本的whl文件下下来，拷贝到OrinNX上，在对应虚拟环境的终端下pip install torch-2.0.0+nv23.05-cp38-cp38-linux_aarch64.whl即可。
![输入图片说明](picture/gitee/20a4247257d535480ad6.png "屏幕截图")

装torchversion，关键是确定好版本，确定什么版本，下什么分支
torchversion的github主页https://github.com/pytorch/vision有给版本对应。可以看到，我下2.0版本的pytorch对应的torchversion的版本是0.15，但是分支里面0.15的又有很多，我干脆下最新的0.15版本的，也就是v0.15.2分支。
![输入图片说明](picture/gitee/635a9b57e581c0eb2bef.png "屏幕截图")
![输入图片说明](picture/gitee/25fc10e3493d9cef2b03.png "屏幕截图")
然后直接运行下面命令，最后一个命令可能需要运行较长时间

```
git clone --branch  v0.15.2 https://github.com/pytorch/vision torchvision
cd torchvision
python setup.py install --user 
```


下权重文件，PlaneRecNet的github的readme里面有给权重文件的下载地址。
https://gitee.com/maxibooksiyi/PlaneRecNet
![输入图片说明](picture/gitee/ece68c6013fc2b3f2afc.png "屏幕截图")

运行
输入文件是data/example_nyu.jpg，会在相同文件夹下输出两个图片，一个深度图，一个平面检测图。
`python3 simple_inference.py --config=PlaneRecNet_101_config --trained_model=weights/PlaneRecNet_101_9_125000.pth --image=data/example_nyu.jpg`

![输入图片说明](picture/gitee/20c03938af060994cdb9.png "屏幕截图")
![输入图片说明](picture/gitee/43a0e4ee4b634c3750a2.png "屏幕截图")