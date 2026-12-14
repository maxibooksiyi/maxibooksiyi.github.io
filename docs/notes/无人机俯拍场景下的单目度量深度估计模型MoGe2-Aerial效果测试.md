# 无人机俯拍场景下的单目度量深度估计模型MoGe2-Aerial效果测试

最近想测试下单目度量深度估计在无人机俯拍场景的效果，也就是基于单张俯拍照片就得到具有真实尺度的深度图，最开始选择的Metric3D v2(具体用的Metric3D v2 ViT-Large)，结果效果很不理想，后来发现有基于MoGe2在无人机俯拍场景做微调后的MoGe2-Aerial，于是便部署测试了下，空中俯拍图像的深度估计效果还是可以的。

MoGe2-Aerial 是以 MoGe2 为基础模型，采用 LoRA（Low-Rank Adaptation）进行参数微调，实现针对无人机航拍场景的适配。

MoGe2-Aerial论文(AerialMetric: Benchmarking and Adapting UAV Monocular Metric Depth Estimation in the Real World)里说，近年来基于深度学习的单目度量深度估计模型在室内、街景等地面场景中已经取得了显著进展，但现有模型的训练数据主要来自地面视角，其训练数据分布与无人机航拍场景的数据分布存在显著差异。

与传统地面视角相比，无人机航拍图像的拍摄角度、飞行高度和相机视场角具有更大的变化范围。尤其是在垂直向下的俯视场景中，地平线等传统地面视角下常见的几何线索显著减弱或缺失，原有的视场角及透视先验难以直接适用于航拍场景。同时，随着飞行高度的增加，地面物体在图像中的投影尺度发生显著变化，进一步加剧了图像空间特征分布与地面场景之间的差异。

所以地面场景中表现稳定的模型在无人机航拍图像上可能输出看似平滑，但在绝对尺度上严重偏离的深度，这就很好解释了Metric3D v2为什么在无人机俯拍图像上的效果不好。

为什么采用LoRA进行参数微调，论文中有消融实验进行说明，完全微调虽然能够取得最高的航拍场景精度，但会导致模型在地面场景上的泛化性能明显下降；而固定ViT主干网络参数，会使模型难以调整其提取航拍图像特征的方式；仅微调Scale Head，则难以修正主干网络对场景三维结构的错误估计，不能仅靠调整度量尺度来充分适应航拍场景。相比之下，LoRA在保留预训练权重的基础上，通过在ViT注意力层和前馈网络中引入并训练低秩适配矩阵，使模型能够学习航拍场景特有的几何特征，同时较好地保留原有的地面场景泛化能力。因此，作者选择 LoRA（r=96），以兼顾航拍场景适应能力与原有模型的泛化性能。

其实还有一个Aerial DepthAnything2，也是基于DepthAnything2模型在无人机航拍场景做微调后得到Aerial DepthAnything2，这个我目前还没有测试。  


简单说下MoGe2-Aerial的部署，通过conda部署很快很方便。 


```
git clone https://github.com/kuieless/AerialMetric.git
cd AerialMetric

pip install -r requirements.txt
pip install -e MoGe/
```

我用了三个数据集的无人机俯拍照片进行了简单测试，包括MARS-LVIG（ https://mars.hku.hk/dataset.html ），MUN-FRL（ https://mun-frl-vil-dataset.readthedocs.io/en/latest/ ）和UseGeo（ https://github.com/3DOM-FBK/UseGeo ），本来是只准备用MARS-LVIG数据集进行测试的，但是后来细看MoGe2-Aerial论文，在其论文图三发现MARS-LVIG似乎是它的训练集之一，它虽然没有直说，但是由于我对MARS-LVIG数据集的场景较为熟悉，可以看出这是MARS-LVIG数据集里的图片，所以我又增加了MUN-FRL数据集和UseGeo数据集的测试。  
![输入图片说明](picture/202611152240.png)
除了测试无人机在空中时候的俯拍单目图像的深度估计之外，我还测试了无人机刚开始停在地面上时俯拍单目图像的深度估计，因为想看看能否借此实现初始时的单目静止初始化。    

总体测试情况而言，对于无人机空中俯拍照片的深度估计MoGe2-Aerial模型整体效果还是可以的，Metric3d v2的效果则不理想。对于无人机停留在地面上时俯拍的照片，MoGe2-Aerial和Metric3d v2的效果都略差，不过Metric3d v2相对好些，可能还需要针对性做下微调。  
对于MoGe2-Aerial也有一些需要注意的，如果是灰度图会很大影响其对实际尺度的估计。
MoGe2-Aerial本身可以估计相机内参，不用提供相机内参，可选参数里可以提供水平视场角，但有时候给视场角反而比不给视场角差，所以我基本就不主动提供水平视场角了，Metric3d v2则可以给它提供完整的相机内参fx fy cx cy，不提供它会按照默认的焦距进行处理，我在运行时都提供了对应的内参数据。   

还有MoGe2-Aerial和Metric3d v2模型估计的深度是到相机平面的距离，不是到相机光心的距离，需要注意。    


下面是具体的一些测试情况，共包含9张空中俯拍照片和4张停留在地面时的俯拍照片的测试，大家可以自行感受。   

## 无人机在空中时俯拍的单目图像深度估计测试  

### 空中图片1
这是MARS-LVIG的HKairport03.bag第50秒左右的下视单目RGB图像，实际距离地面70米，参考的/dji_osdk_ros/rtk_position的海拔高度数据，减去起飞时的海拔高度得到的，此图也是拍摄于起飞点上方，如果飞远了而且不是平坦地面起飞点时的海拔也没有参考价值，所以此图通过减去起飞点时候的海拔得到的对地高度70米是可靠的。   
![输入图片说明](picture/202611101820image.png)    
下面是运行MoGe2-Aerial模型的终端打印和生成的对应深度伪彩色可视化图，MoGe2-Aerial模型会在终端给出深度范围如depth range: [63.04, 86.55] m，同时会在生成的深度伪彩色可视化图上面标注出两个点的深度值，然后再和根据同时刻无人机的海拔高度数据得到的对地高度进行对比，我们通过这么对比来简单判断模型估计的深度是否准确或者说在合理范围内，虽然算不上非常严格的定量测试，就是比如细扣每个地图点的深度是否准确，但是能大体看出MoGe2-Aerial模型估计的深度是否合理。  

总体可以看到这次估计得还是挺准的，图像深度范围 [63.04, 86.55] m和深度伪彩色可视化图上面标注出两个点的深度值与我们70米的离地高度相差不大，当然MARS-LVIG本身也是MoGe2-Aerial的训练集，准也是应该的。    



```
(aerialmetric) maxi@maxi:~/projects/AerialMetric$ python demo_infer.py \
>     --input ./test/images/202611101820image.png \
>     --model lora \
>     --checkpoint ./weights/Moge2-Aerial.pt \
>     --device cuda \
>     --fp16 \
>     --resize 448 \
>     --resolution_level 5 \
>     --output ./test/output \
>     --save_components

[LoRA Engine] initializing...
   LoRA rank=96, alpha=192
   Intrinsics mode=none
   Loading LoRA weights...
Model loaded in 57.5s

[1/1] 202611101820image  (2448x2048)
  Inference: 46.81s  |  depth range: [63.04, 86.55] m
  FoV: x=78.429°  y=68.775°  diag=93.606°  fx=0.6 fy=0.7
  Saved: ./test/output/202611101820image_depth.npy  (19584 KB)
  Saved: ./test/output/202611101820image_depth_annotated.png  (1654 KB)
    Point 1: ( 155,  377)  depth = 79.248 m
    Point 2: (2094, 1919)  depth = 70.964 m
Matplotlib is building the font cache; this may take a moment.

============================================================
Done. 1 frame(s) → ./test/output/
  Total inference: 46.8s  |  Avg: 46.81s/frame
  Per frame: *_depth.npy  *_depth_annotated.png  *_colorbar.png  *_meta.json
             *_depth_vis.png  (standalone)
============================================================
```
![输入图片说明](picture/202611101820image_depth_annotated.png)

也用Metric3D v2的Metric3D v2 ViT-Large模型跑了下，还提供了相机内参。  
下面是Metric3d v2输出的终端打印和对应深度伪彩色可视化图。
Metric3d v2会在终端打印出平均深度，深度中位数，最小深度，最大深度，和图像中心位置深度。       
```
Depth mean: 13.15151 m
Depth median: 13.076962 m
Depth min: 9.38627 m
Depth max: 15.834939 m
Center depth: 12.474674 m
```
可以看到和实际70米的对地高度相差比较大     
```
(metric3d) maxi@maxi:~/projects/Metric3D$ python infer_image_2.py /home/maxi/202611101820image.png --fx 1451.28 --fy 1451.29 --cx 1177.5 --cy 1043.5
GPU: NVIDIA GeForce GTX 1060

========== Input Image ==========
Image: /home/maxi/202611101820image.png
Resolution: 2448 x 2048

========== Camera Intrinsics ==========
fx: 1451.28
fy: 1451.29
cx: 1177.5
cy: 1043.5

========== Model Loading ==========
Model: metric3d_vit_large
Weight: /home/maxi/projects/Metric3D/weight/metric_depth_vit_large_800k.pth
Blocksparse is not available: the current GPU does not expose Tensor cores
Model loaded successfully!
===================================

========== Preprocessing ==========
Resize scale: 0.30078125
Resized image: 736 x 616
Model input size: (616, 1064)
Padding top: 0
Padding bottom: 0
Padding left: 164
Padding right: 164
Resized fx: 436.5178125
Resized fy: 436.5208203125
Padded cx: 518.169921875
Padded cy: 313.865234375
Depth scale: 0.4365178125

Running inference...

========== Inference ==========
Model: metric3d_vit_large
Inference time: 33.59292912483215 seconds
Inference FPS: 0.02976816925621387
Peak GPU memory: 2371.62 MiB

Output filename prefix: 202611101820image_vit_large

========== Results ==========
Model: metric3d_vit_large
Depth shape: (2048, 2448)
Depth mean: 13.15151 m
Depth median: 13.076962 m
Depth min: 9.38627 m
Depth max: 15.834939 m
Center depth: 12.474674 m
Valid pixels: 5013504

========== Saved Files ==========
output/202611101820image_vit_large_depth.npy
output/202611101820image_vit_large_depth_mm.png
output/202611101820image_vit_large_depth_vis.png

Output directory: output
=================================


```
![输入图片说明](picture/202611101820image_vit_large_depth_vis.png)  

还测试了其对应的灰度图。   
![输入图片说明](picture/202611101820image_gray.png)  
可以看到灰度图对MoGe2-Aerial模型的深度估计有明显影响，绝对尺度受到影响，相对深度看着还可以。      
```
(aerialmetric) maxi@maxi:~/projects/AerialMetric$ python demo_infer.py       --input ./test/images/202611101820image_gray.png       --model lora       --checkpoint ./weights/Moge2-Aerial.pt       --device cuda       --fp16       --resize 448       --resolution_level 5       --output ./test/output       --save_components

[LoRA Engine] initializing...
   LoRA rank=96, alpha=192
   Intrinsics mode=none
   Loading LoRA weights...
Model loaded in 170.6s

[1/1] 202611101820image_gray  (2448x2048)
  Inference: 134.85s  |  depth range: [101.55, 140.58] m
  FoV: x=59.499°  y=51.221°  diag=73.441°  fx=0.9 fy=1.0
  Saved: ./test/output/202611101820image_gray_depth.npy  (19584 KB)
  Saved: ./test/output/202611101820image_gray_depth_annotated.png  (1505 KB)
    Point 1: ( 155,  377)  depth = 125.906 m
    Point 2: (2094, 1919)  depth = 112.356 m

============================================================
Done. 1 frame(s) → ./test/output/
  Total inference: 134.9s  |  Avg: 134.85s/frame
  Per frame: *_depth.npy  *_depth_annotated.png  *_colorbar.png  *_meta.json
             *_depth_vis.png  (standalone)
============================================================

```
![输入图片说明](picture/202611101820image_gray_depth_annotated.png)


### 空中图片2
这是MARS-LVIG数据集的HKairport03bag包的162秒左右的下视图像，实际距离地面高度80米，参考的/dji_osdk_ros/rtk_position的海拔高度数据，减去起飞时的海拔高度得到，此时离起飞点不远，而且是在机场这种水平地面上方，所以可以通过减去起飞时候的海拔数据得到对地高度。     
![输入图片说明](picture/202611111022image-HKairport03-162S.png)

```
(aerialmetric) maxi@maxi:~/projects/AerialMetric$ python demo_infer.py       --input ./test/images/202611111022image-HKairport03-162S.png       --model lora       --checkpoint ./weights/Moge2-Aerial.pt       --device cuda       --fp16       --resize 448       --resolution_level 5       --output ./test/output       --save_components

[LoRA Engine] initializing...
   LoRA rank=96, alpha=192
   Intrinsics mode=none
   Loading LoRA weights...
Model loaded in 44.1s

[1/1] 202611111022image-HKairport03-162S  (2448x2048)
  Inference: 37.84s  |  depth range: [54.96, 96.89] m
  FoV: x=79.591°  y=69.882°  diag=94.787°  fx=0.6 fy=0.7
  Saved: ./test/output/202611111022image-HKairport03-162S_depth.npy  (19584 KB)
  Saved: ./test/output/202611111022image-HKairport03-162S_depth_annotated.png  (1375 KB)
    Point 1: ( 155,  377)  depth = 60.709 m
    Point 2: (2094, 1919)  depth = 87.310 m

============================================================
Done. 1 frame(s) → ./test/output/
  Total inference: 37.8s  |  Avg: 37.84s/frame
  Per frame: *_depth.npy  *_depth_annotated.png  *_colorbar.png  *_meta.json
             *_depth_vis.png  (standalone)
============================================================

```

![输入图片说明](picture/202611111022image-HKairport03-162S_depth_annotated.png)


### 空中图片3
这是MARS-LVIG数据集的AMtown03.bag的100秒的下视图像，在起飞点上方，距离地面高度80米，参考的/dji_osdk_ros/rtk_position的海拔高度数据，减去起飞时的海拔高度得到。    
![输入图片说明](picture/202611111137image-AMtown03-100S.png)  
```
(aerialmetric) maxi@maxi:~/projects/AerialMetric$ python demo_infer.py       --input ./test/images/202611111137image-AMtown03-100S.png       --model lora       --checkpoint ./weights/Moge2-Aerial.pt       --device cuda       --fp16       --resize 448       --resolution_level 5       --output ./test/output       --save_components

[LoRA Engine] initializing...
   LoRA rank=96, alpha=192
   Intrinsics mode=none
   Loading LoRA weights...
Model loaded in 58.3s

[1/1] 202611111137image-AMtown03-100S  (2448x2048)
  Inference: 42.08s  |  depth range: [75.48, 90.54] m
  FoV: x=77.349°  y=67.748°  diag=92.503°  fx=0.6 fy=0.7
  Saved: ./test/output/202611111137image-AMtown03-100S_depth.npy  (19584 KB)
  Saved: ./test/output/202611111137image-AMtown03-100S_depth_annotated.png  (3366 KB)
    Point 1: ( 155,  377)  depth = 86.881 m
    Point 2: (2094, 1919)  depth = 87.519 m

============================================================
Done. 1 frame(s) → ./test/output/
  Total inference: 42.1s  |  Avg: 42.08s/frame
  Per frame: *_depth.npy  *_depth_annotated.png  *_colorbar.png  *_meta.json
             *_depth_vis.png  (standalone)
============================================================

```

![输入图片说明](picture/202611111137image-AMtown03-100S_depth_annotated.png)  

用Metric3d v2的1.5G的metric3d_vit_large模型估也依旧不是很理想   
```
(metric3d) maxi@maxi:~/projects/Metric3D$ python infer_image_2.py /home/maxi/202611111137image-AMtown03-100S.png --fx 1453.72 --fy 1453.28 --cx 1172.18 --cy 1041.78
GPU: NVIDIA GeForce GTX 1060

========== Input Image ==========
Image: /home/maxi/202611111137image-AMtown03-100S.png
Resolution: 2448 x 2048

========== Camera Intrinsics ==========
fx: 1453.72
fy: 1453.28
cx: 1172.18
cy: 1041.78

========== Model Loading ==========
Model: metric3d_vit_large
Weight: /home/maxi/projects/Metric3D/weight/metric_depth_vit_large_800k.pth
Blocksparse is not available: the current GPU does not expose Tensor cores
Model loaded successfully!
===================================

========== Preprocessing ==========
Resize scale: 0.30078125
Resized image: 736 x 616
Model input size: (616, 1064)
Padding top: 0
Padding bottom: 0
Padding left: 164
Padding right: 164
Resized fx: 437.25171875
Resized fy: 437.119375
Padded cx: 516.569765625
Padded cy: 313.347890625
Depth scale: 0.43725171875

Running inference...

========== Inference ==========
Model: metric3d_vit_large
Inference time: 34.328773021698 seconds
Inference FPS: 0.029130082784139578
Peak GPU memory: 2371.62 MiB

Output filename prefix: 202611111137image-AMtown03-100S_vit_large

========== Results ==========
Model: metric3d_vit_large
Depth shape: (2048, 2448)
Depth mean: 18.414936 m
Depth median: 17.564342 m
Depth min: 0.04372784 m
Depth max: 26.468542 m
Center depth: 16.5101 m
Valid pixels: 5013504

========== Saved Files ==========
output/202611111137image-AMtown03-100S_vit_large_depth.npy
output/202611111137image-AMtown03-100S_vit_large_depth_mm.png
output/202611111137image-AMtown03-100S_vit_large_depth_vis.png

Output directory: output
=================================

```
![输入图片说明](picture/202611111137image-AMtown03-100S_vit_large_depth_vis.png)


### 空中图片4
这是MARS-LVIG数据集的HKisland03.bag第248秒的下视图像，当时实际海拔是95米（/dji_osdk_ros/rtk_position的海拔高度数据），不是离地高度，就是海拔，因为已经距离起飞点较远了，但是可以看到海面，所以正好可以参考海拔高度作为其到海面的距离，这样来对比估计的深度是否准确。        
![输入图片说明](picture/202611112114image-HKisland-248S.png)
```
(aerialmetric) maxi@maxi:~/projects/AerialMetric$ python demo_infer.py       --input ./test/images/202611112114image-HKisland-248S.png       --model lora       --checkpoint ./weights/Moge2-Aerial.pt       --device cuda       --fp16       --resize 448       --resolution_level 5       --output ./test/output       --save_components

[LoRA Engine] initializing...
   LoRA rank=96, alpha=192
   Intrinsics mode=none
   Loading LoRA weights...
Model loaded in 58.8s

[1/1] 202611112114image-HKisland-248S  (2448x2048)
  Inference: 52.33s  |  depth range: [61.43, 93.17] m
  FoV: x=68.022°  y=59.016°  diag=82.741°  fx=0.7 fy=0.9
  Saved: ./test/output/202611112114image-HKisland-248S_depth.npy  (19584 KB)
  Saved: ./test/output/202611112114image-HKisland-248S_depth_annotated.png  (996 KB)
    Point 1: ( 155,  377)  depth = 84.238 m
    Point 2: (2094, 1919)  depth = 83.246 m

============================================================
Done. 1 frame(s) → ./test/output/
  Total inference: 52.3s  |  Avg: 52.33s/frame
  Per frame: *_depth.npy  *_depth_annotated.png  *_colorbar.png  *_meta.json
             *_depth_vis.png  (standalone)
============================================================

```

![输入图片说明](picture/202611112114image-HKisland-248S_depth_annotated.png)




### 空中图片5
下面用MUN-FRL数据集里的图片测试，这就不是MoGe2-Aerial的训练集了。  

这是MUN-FRL数据集的flight_dataset2.bag里第106秒的图像，在起飞点上方，离地高度是30米（从海拔40米到海拔70米，从/fix话题可以得到对应海拔）
![输入图片说明](picture/MUN-FRL-flight_dataset2-106S.png)
MoGe2-Aerial估计的图片中的深度范围是[24.88, 34.47] m，和实际的离地高度30米算是合理的。  
```
(aerialmetric) maxi@maxi:~/projects/AerialMetric$ python demo_infer.py       --input ./test/images/MUN-FRL-flight_dataset2-106S.png       --model lora       --checkpoint ./weights/Moge2-Aerial.pt       --device cuda       --fp16       --resize 448       --resolution_level 5       --output ./test/output       --save_components

[LoRA Engine] initializing...
   LoRA rank=96, alpha=192
   Intrinsics mode=none
   Loading LoRA weights...
Model loaded in 66.6s

[1/1] MUN-FRL-flight_dataset2-106S  (1440x1080)
  Inference: 47.13s  |  depth range: [24.88, 34.47] m
  FoV: x=81.675°  y=65.906°  diag=94.427°  fx=0.6 fy=0.8
  Saved: ./test/output/MUN-FRL-flight_dataset2-106S_depth.npy  (6075 KB)
  Saved: ./test/output/MUN-FRL-flight_dataset2-106S_depth_annotated.png  (520 KB)
    Point 1: ( 371,  823)  depth = 31.086 m
    Point 2: (1399,  206)  depth = 26.304 m

============================================================
Done. 1 frame(s) → ./test/output/
  Total inference: 47.1s  |  Avg: 47.13s/frame
  Per frame: *_depth.npy  *_depth_annotated.png  *_colorbar.png  *_meta.json
             *_depth_vis.png  (standalone)
============================================================

```

![输入图片说明](picture/MUN-FRL-flight_dataset2-106S_depth_annotated.png)

如果给视场角（-- fov_x 127.6，视场角数据来自MUN-FRL论文里）反而没有那么准了，很奇怪。  

```
(aerialmetric) maxi@maxi:~/projects/AerialMetric$ python demo_infer.py       --input ./test/images/MUN-FRL-flight_dataset2-106S.png       --model lora       --checkpoint ./weights/Moge2-Aerial.pt       --device cuda       --fp16       --resize 448       --resolution_level 5   -- fov_x 127.6    --output ./test/output      --save_components  

```

![输入图片说明](picture/MUN-FRL-flight_dataset2-106S_depth_annotated_1.png)

### 空中图片6
这是MUN-FRL数据集的flight_dataset5_fixed第294秒的图像，因为看得到海，所以直接借助海拔数据，海拔是62米，结果它预测的最大高度就是62，这个狠。  虽然视场角估计得没那么对。    
![输入图片说明](picture/MUN-FRL-flight_dataset5_fixed-294S-62m.png)  
```
(aerialmetric) maxi@maxi:~/projects/AerialMetric$ python demo_infer.py       --input ./test/images/MUN-FRL-flight_dataset5_fixed-294S-62m.png       --model lora       --checkpoint ./weights/Moge2-Aerial.pt       --device cuda       --fp16       --resize 448       --resolution_level 5       --output ./test/output       --save_components

[LoRA Engine] initializing...
   LoRA rank=96, alpha=192
   Intrinsics mode=none
   Loading LoRA weights...
Model loaded in 61.8s

[1/1] MUN-FRL-flight_dataset5_fixed-294S-62m  (1440x1080)
  Inference: 46.47s  |  depth range: [39.91, 62.73] m
  FoV: x=73.094°  y=58.142°  diag=85.633°  fx=0.7 fy=0.9
  Saved: ./test/output/MUN-FRL-flight_dataset5_fixed-294S-62m_depth.npy  (6075 KB)
  Saved: ./test/output/MUN-FRL-flight_dataset5_fixed-294S-62m_depth_annotated.png  (600 KB)
    Point 1: ( 371,  823)  depth = 47.642 m
    Point 2: (1399,  206)  depth = 43.617 m

============================================================
Done. 1 frame(s) → ./test/output/
  Total inference: 46.5s  |  Avg: 46.47s/frame
  Per frame: *_depth.npy  *_depth_annotated.png  *_colorbar.png  *_meta.json
             *_depth_vis.png  (standalone)
============================================================

```


![输入图片说明](picture/MUN-FRL-flight_dataset5_fixed-294S-62m_depth_annotated.png)


### 空中图片7
这是MUN-FRL数据集的flight_dataset5_fixed.bag第524秒时的图像，此时海拔70米，参考距离海面的距离   
![输入图片说明](picture/MUN-FRL-flight_dataset5_fixed-524S-70m.png)
```
(aerialmetric) maxi@maxi:~/projects/AerialMetric$ python demo_infer.py       --input ./test/images/MUN-FRL-flight_dataset5_fixed-524S-70m.png       --model lora       --checkpoint ./weights/Moge2-Aerial.pt       --device cuda       --fp16       --resize 448       --resolution_level 5       --output ./test/output       --save_components

[LoRA Engine] initializing...
   LoRA rank=96, alpha=192
   Intrinsics mode=none
   Loading LoRA weights...
Model loaded in 60.3s

[1/1] MUN-FRL-flight_dataset5_fixed-524S-70m  (1440x1080)
  Inference: 47.18s  |  depth range: [51.20, 99.64] m
  FoV: x=67.842°  y=53.531°  diag=80.103°  fx=0.7 fy=1.0
  Saved: ./test/output/MUN-FRL-flight_dataset5_fixed-524S-70m_depth.npy  (6075 KB)
  Saved: ./test/output/MUN-FRL-flight_dataset5_fixed-524S-70m_depth_annotated.png  (612 KB)
    Point 1: ( 371,  823)  depth = 52.707 m
    Point 2: (1399,  206)  depth = 88.451 m

============================================================
Done. 1 frame(s) → ./test/output/
  Total inference: 47.2s  |  Avg: 47.18s/frame
  Per frame: *_depth.npy  *_depth_annotated.png  *_colorbar.png  *_meta.json
             *_depth_vis.png  (standalone)
============================================================

```

![输入图片说明](picture/MUN-FRL-flight_dataset5_fixed-524S-70m_depth_annotated.png)


### 空中图片8
这是MUN-FRL数据集的flight_dataset5_fixed.bag在600秒左右时刻的图像(准确时间没有记下来)，海拔是75米。这个效果就略差点了，最远位置应该涞水是图片右下方的海面，但实际估计得不太对，不过这张图片的海面确实不仔细看分辨不出来，但整体尺度还是在可接受范围内，估计出的最远深度是69.84m。     
![输入图片说明](picture/MUN-FRL-flight_dataset5_fixed-600zuoyouS-75m.png)  
```
(aerialmetric) maxi@maxi:~/projects/AerialMetric$ python demo_infer.py       --input ./test/images/MUN-FRL-flight_dataset5_fixed-600zuoyouS-75m.png       --model lora       --checkpoint ./weights/Moge2-Aerial.pt       --device cuda       --fp16       --resize 448       --resolution_level 5       --output ./test/output       --save_components

[LoRA Engine] initializing...
   LoRA rank=96, alpha=192
   Intrinsics mode=none
   Loading LoRA weights...
Model loaded in 58.1s

[1/1] MUN-FRL-flight_dataset5_fixed-600zuoyouS-75m  (1440x1080)
  Inference: 43.70s  |  depth range: [58.62, 69.84] m
  FoV: x=76.082°  y=60.812°  diag=88.729°  fx=0.6 fy=0.9
  Saved: ./test/output/MUN-FRL-flight_dataset5_fixed-600zuoyouS-75m_depth.npy  (6075 KB)
  Saved: ./test/output/MUN-FRL-flight_dataset5_fixed-600zuoyouS-75m_depth_annotated.png  (719 KB)
    Point 1: ( 371,  823)  depth = 59.965 m
    Point 2: (1399,  206)  depth = 66.758 m

============================================================
Done. 1 frame(s) → ./test/output/
  Total inference: 43.7s  |  Avg: 43.70s/frame
  Per frame: *_depth.npy  *_depth_annotated.png  *_colorbar.png  *_meta.json
             *_depth_vis.png  (standalone)
============================================================
```

![输入图片说明](picture/MUN-FRL-flight_dataset5_fixed-600zuoyouS-75m_depth_annotated.png)





### 空中图片9
这是UseGeo数据集dataset1的2021-04-23_13-17-12_S2223314_DxO.png。
原始图片是30M上传不了，这里上传的是压缩为9M大小的图片，分辨率一样。  
![](picture/usegeo-dataset1-2021-04-23_13-17-12_S2223314_DxO-80m_yasuo.jpg)  
这个数据集说它的平均对地高度是在80米  https://github.com/3DOM-FBK/UseGeo  
![输入图片说明](picture/202611131628.png)  
这个数据集也不是MoGe2-Aerial的训练集，可以看到下面MoGe2-Aerial估计的深度范围是 [73.75, 89.30] m，可以说是非常合理了。   
```
(aerialmetric) maxi@maxi:~/projects/AerialMetric$ python demo_infer.py       --input ./test/images/usegeo-dataset1-2021-04-23_13-17-12_S2223314_DxO-80m.jpg       --model lora       --checkpoint ./weights/Moge2-Aerial.pt       --device cuda       --fp16       --resize 448       --resolution_level 5       --output ./test/output   --no_npy    --save_components

[LoRA Engine] initializing...
   LoRA rank=96, alpha=192
   Intrinsics mode=none
   Loading LoRA weights...
Model loaded in 39.3s

[1/1] usegeo-dataset1-2021-04-23_13-17-12_S2223314_DxO-80m  (7952x5304)
  Inference: 41.66s  |  depth range: [73.75, 89.30] m
  FoV: x=80.295°  y=57.933°  diag=90.508°  fx=0.6 fy=0.9
  Saved: ./test/output/usegeo-dataset1-2021-04-23_13-17-12_S2223314_DxO-80m_depth_annotated.png  (8488 KB)
    Point 1: (5386,  408)  depth = 84.010 m
    Point 2: ( 118, 1953)  depth = 76.278 m

============================================================
Done. 1 frame(s) → ./test/output/
  Total inference: 41.7s  |  Avg: 41.66s/frame
  Per frame: *_depth.npy  *_depth_annotated.png  *_colorbar.png  *_meta.json
             *_depth_vis.png  (standalone)
============================================================

```

![输入图片说明](picture/usegeo-dataset1-2021-04-23_13-17-12_S2223314_DxO-80m_depth_annotated.png)  
![输入图片说明](picture/usegeo-dataset1-2021-04-23_13-17-12_S2223314_DxO-80m_colorbar.png)


## 无人机停在地面上时俯拍单目图像的深度估计测试  


对于这种无人机停在地面上时的对地画面估计的深度MoGe2-Aerial模型还不是很理想，Metric3d v2反而显得相对准一些。或许MoGe2-Aerial或Metric3d v2模型在这种场景还需要针对性微调下才行。当然无人机停在地面上时俯拍的单目图像的深度估计确实更具有挑战性，因为确实特征偏少。        

### 地面图片1
我们先还是用MARS-LVIG数据集里面的下视图像，MARS-LVIG里用的是DJI M300无人机进行采集的，下视相机安装如下图所示。  
![输入图片说明](picture/202611141533.png)
DJI M300的高度是43厘米（不含图中的机载计算机，就单纯的DJI M300的高度），目测粗略估计下视海康威视相机距离地面应该15-20厘米左右。我们通过这个来简单判断模型估计的深度是否准确。     


MARS-LVIG数据集AMtown03.bag包刚开始的画面，也就是无人机停在地面上时的俯拍图像。    
![输入图片说明](picture/292611112043image-AMtown03-1S.png)  
MoGe2-Aerial模型估计出的深度是1米多，很明显不对。  
```
(aerialmetric) maxi@maxi:~/projects/AerialMetric$ python demo_infer.py       --input ./test/images/292611112043image-AMtown03-1S.png       --model lora       --checkpoint ./weights/Moge2-Aerial.pt       --device cuda       --fp16       --resize 448       --resolution_level 5       --output ./test/output       --save_components

[LoRA Engine] initializing...
   LoRA rank=96, alpha=192
   Intrinsics mode=none
   Loading LoRA weights...
Model loaded in 62.2s

[1/1] 292611112043image-AMtown03-1S  (2448x2048)
  Inference: 50.94s  |  depth range: [1.58, 2.02] m
  FoV: x=86.063°  y=76.12°  diag=101.246°  fx=0.5 fy=0.6
  Saved: ./test/output/292611112043image-AMtown03-1S_depth.npy  (19584 KB)
  Saved: ./test/output/292611112043image-AMtown03-1S_depth_annotated.png  (660 KB)
    Point 1: ( 155,  377)  depth = 1.975 m
    Point 2: (2094, 1919)  depth = 1.618 m

============================================================
Done. 1 frame(s) → ./test/output/
  Total inference: 50.9s  |  Avg: 50.94s/frame
  Per frame: *_depth.npy  *_depth_annotated.png  *_colorbar.png  *_meta.json
             *_depth_vis.png  (standalone)
============================================================

```

![输入图片说明](picture/292611112043image-AMtown03-1S_depth_annotated.png)  

Metric3d v2估计出的深度在50厘米左右，虽然也不对，但相比MoGe2-Aerial而言要准一些。    
```
(metric3d) maxi@maxi:~/projects/Metric3D$ python infer_image_2.py /home/maxi/MARSLVIG-AMtown03-1S.png --fx 1453.72 --fy 1453.28 --cx 1172.18 --cy 1041.78
GPU: NVIDIA GeForce GTX 1060

========== Input Image ==========
Image: /home/maxi/MARSLVIG-AMtown03-1S.png
Resolution: 2448 x 2048

========== Camera Intrinsics ==========
fx: 1453.72
fy: 1453.28
cx: 1172.18
cy: 1041.78

========== Model Loading ==========
Model: metric3d_vit_large
Weight: /home/maxi/projects/Metric3D/weight/metric_depth_vit_large_800k.pth
Blocksparse is not available: the current GPU does not expose Tensor cores
Model loaded successfully!
===================================

========== Preprocessing ==========
Resize scale: 0.30078125
Resized image: 736 x 616
Model input size: (616, 1064)
Padding top: 0
Padding bottom: 0
Padding left: 164
Padding right: 164
Resized fx: 437.25171875
Resized fy: 437.119375
Padded cx: 516.569765625
Padded cy: 313.347890625
Depth scale: 0.43725171875

Running inference...

========== Inference ==========
Model: metric3d_vit_large
Inference time: 27.968791007995605 seconds
Inference FPS: 0.03575413752114362
Peak GPU memory: 2371.62 MiB

Output filename prefix: MARSLVIG-AMtown03-1S_vit_large

========== Results ==========
Model: metric3d_vit_large
Depth shape: (2048, 2448)
Depth mean: 0.55955404 m
Depth median: 0.5566757 m
Depth min: 0.04372784 m
Depth max: 0.65502363 m
Center depth: 0.5470436 m
Valid pixels: 5013504

========== Saved Files ==========
output/MARSLVIG-AMtown03-1S_vit_large_depth.npy
output/MARSLVIG-AMtown03-1S_vit_large_depth_mm.png
output/MARSLVIG-AMtown03-1S_vit_large_depth_vis.png

Output directory: output
=================================
```
![输入图片说明](picture/MARSLVIG-AMtown03-1S_vit_large_depth_vis.png)

### 地面图片2
MARS-LVIG数据集HKairport03.bag包刚开始的画面，也就是无人机停在地面上时的俯拍图像。    
![输入图片说明](picture/MARSLVIG-HKairport03-1S.png)  
```
(aerialmetric) maxi@maxi:~/projects/AerialMetric$ python demo_infer.py       --input ./test/images/MARSLVIG-HKairport03-1S.png       --model lora       --checkpoint ./weights/Moge2-Aerial.pt       --device cuda       --fp16       --resize 448       --resolution_level 5       --output ./test/output      --save_components

[LoRA Engine] initializing...
   LoRA rank=96, alpha=192
   Intrinsics mode=none
   Loading LoRA weights...
Model loaded in 49.5s

[1/1] MARSLVIG-HKairport03-1S  (2448x2048)
  Inference: 41.39s  |  depth range: [1.20, 1.43] m
  FoV: x=86.166°  y=76.221°  diag=101.348°  fx=0.5 fy=0.6
  Saved: ./test/output/MARSLVIG-HKairport03-1S_depth.npy  (19584 KB)
  Saved: ./test/output/MARSLVIG-HKairport03-1S_depth_annotated.png  (689 KB)
    Point 1: ( 155,  377)  depth = 1.288 m
    Point 2: (2094, 1919)  depth = 1.393 m

============================================================
Done. 1 frame(s) → ./test/output/
  Total inference: 41.4s  |  Avg: 41.39s/frame
  Per frame: *_depth.npy  *_depth_annotated.png  *_colorbar.png  *_meta.json
             *_depth_vis.png  (standalone)
============================================================

```

![输入图片说明](picture/MARSLVIG-HKairport03-1S_depth_annotated.png)

下面是Metric3d v2的估计  
```
(metric3d) maxi@maxi:~/projects/Metric3D$ python infer_image_2.py /home/maxi/MARSLVIG-HKairport03-1S.png --fx 1451.28 --fy 1451.29 --cx 1177.5 --cy 1043.5
GPU: NVIDIA GeForce GTX 1060

========== Input Image ==========
Image: /home/maxi/MARSLVIG-HKairport03-1S.png
Resolution: 2448 x 2048

========== Camera Intrinsics ==========
fx: 1451.28
fy: 1451.29
cx: 1177.5
cy: 1043.5

========== Model Loading ==========
Model: metric3d_vit_large
Weight: /home/maxi/projects/Metric3D/weight/metric_depth_vit_large_800k.pth
Blocksparse is not available: the current GPU does not expose Tensor cores
Model loaded successfully!
===================================

========== Preprocessing ==========
Resize scale: 0.30078125
Resized image: 736 x 616
Model input size: (616, 1064)
Padding top: 0
Padding bottom: 0
Padding left: 164
Padding right: 164
Resized fx: 436.5178125
Resized fy: 436.5208203125
Padded cx: 518.169921875
Padded cy: 313.865234375
Depth scale: 0.4365178125

Running inference...

========== Inference ==========
Model: metric3d_vit_large
Inference time: 27.92015814781189 seconds
Inference FPS: 0.03581641603553633
Peak GPU memory: 2371.62 MiB

Output filename prefix: MARSLVIG-HKairport03-1S_vit_large

========== Results ==========
Model: metric3d_vit_large
Depth shape: (2048, 2448)
Depth mean: 0.5933021 m
Depth median: 0.5938566 m
Depth min: 0.5523219 m
Depth max: 0.65273774 m
Center depth: 0.5936261 m
Valid pixels: 5013504

========== Saved Files ==========
output/MARSLVIG-HKairport03-1S_vit_large_depth.npy
output/MARSLVIG-HKairport03-1S_vit_large_depth_mm.png
output/MARSLVIG-HKairport03-1S_vit_large_depth_vis.png

Output directory: output
=================================

```
![输入图片说明](picture/MARSLVIG-HKairport03-1S_vit_large_depth_vis.png)

### 地面图片3
MARS-LVIG数据集HKisland03.bag包刚开始的画面，也就是无人机停在地面上时的俯拍图像。    
![输入图片说明](picture/MARSLVIG-HKisland03-4S.png)   
```
(aerialmetric) maxi@maxi:~/projects/AerialMetric$ python demo_infer.py       --input ./test/images/MARSLVIG-HKisland03-4S.png       --model lora       --checkpoint ./weights/Moge2-Aerial.pt       --device cuda       --fp16       --resize 448       --resolution_level 5       --output ./test/output      --save_components 
[LoRA Engine] initializing...
   LoRA rank=96, alpha=192
   Intrinsics mode=none
   Loading LoRA weights...
Model loaded in 58.8s

[1/1] MARSLVIG-HKisland03-4S  (2448x2048)
  Inference: 42.75s  |  depth range: [2.13, 2.93] m
  FoV: x=88.034°  y=78.043°  diag=103.175°  fx=0.5 fy=0.6
  Saved: ./test/output/MARSLVIG-HKisland03-4S_depth.npy  (19584 KB)
  Saved: ./test/output/MARSLVIG-HKisland03-4S_depth_annotated.png  (764 KB)
    Point 1: ( 155,  377)  depth = 2.881 m
    Point 2: (2094, 1919)  depth = 2.206 m

============================================================
Done. 1 frame(s) → ./test/output/
  Total inference: 42.8s  |  Avg: 42.75s/frame
  Per frame: *_depth.npy  *_depth_annotated.png  *_colorbar.png  *_meta.json
             *_depth_vis.png  (standalone)
============================================================

```

![输入图片说明](picture/MARSLVIG-HKisland03-4S_depth_annotated.png)

下面是Metric3d v2的估计  
```
(metric3d) maxi@maxi:~/projects/Metric3D$ python infer_image_2.py /home/maxi/MARSLVIG-HKisland03-4S.png --fx 1444.43 --fy 1444.34 --cx 1177.8 --cy 1043.6
GPU: NVIDIA GeForce GTX 1060

========== Input Image ==========
Image: /home/maxi/MARSLVIG-HKisland03-4S.png
Resolution: 2448 x 2048

========== Camera Intrinsics ==========
fx: 1444.43
fy: 1444.34
cx: 1177.8
cy: 1043.6

========== Model Loading ==========
Model: metric3d_vit_large
Weight: /home/maxi/projects/Metric3D/weight/metric_depth_vit_large_800k.pth
Blocksparse is not available: the current GPU does not expose Tensor cores
Model loaded successfully!
===================================

========== Preprocessing ==========
Resize scale: 0.30078125
Resized image: 736 x 616
Model input size: (616, 1064)
Padding top: 0
Padding bottom: 0
Padding left: 164
Padding right: 164
Resized fx: 434.4574609375
Resized fy: 434.430390625
Padded cx: 518.2601562499999
Padded cy: 313.8953125
Depth scale: 0.4344574609375

Running inference...

========== Inference ==========
Model: metric3d_vit_large
Inference time: 27.320216417312622 seconds
Inference FPS: 0.03660293113074709
Peak GPU memory: 2371.62 MiB

Output filename prefix: MARSLVIG-HKisland03-4S_vit_large

========== Results ==========
Model: metric3d_vit_large
Depth shape: (2048, 2448)
Depth mean: 0.7562834 m
Depth median: 0.7462286 m
Depth min: 0.6179013 m
Depth max: 0.9561809 m
Center depth: 0.74711835 m
Valid pixels: 5013504

========== Saved Files ==========
output/MARSLVIG-HKisland03-4S_vit_large_depth.npy
output/MARSLVIG-HKisland03-4S_vit_large_depth_mm.png
output/MARSLVIG-HKisland03-4S_vit_large_depth_vis.png

Output directory: output
=================================

```
![输入图片说明](picture/MARSLVIG-HKisland03-4S_vit_large_depth_vis.png)

### 地面图片4
下面选择了一张MUN-FRL数据集flight_dataset2.bag包初始起飞前的俯拍画面，这个石头等特征点较多。  
![输入图片说明](picture/MUN-FRL-flight_dataset2-7S.png)  
根据MUN-FRL数据集公布的照片和数据以及DJI M600无人机的实际尺寸，估算DJI M600无人机上安装的下视摄像头距离地面可能在十几厘米左右。  
![输入图片说明](picture/202611151457.png)  
![输入图片说明](picture/202611151501.png)
```
(aerialmetric) maxi@maxi:~/projects/AerialMetric$ python demo_infer.py       --input ./test/images/MUN-FRL-flight_dataset2-7S.png       --model lora       --checkpoint ./weights/Moge2-Aerial.pt       --device cuda       --fp16       --resize 448       --resolution_level 5       --output ./test/output      --save_components

[LoRA Engine] initializing...
   LoRA rank=96, alpha=192
   Intrinsics mode=none
   Loading LoRA weights...
Model loaded in 51.8s

[1/1] MUN-FRL-flight_dataset2-7S  (1440x1080)
  Inference: 40.85s  |  depth range: [1.75, 3.39] m
  FoV: x=63.785°  y=50.037°  diag=75.754°  fx=0.8 fy=1.1
  Saved: ./test/output/MUN-FRL-flight_dataset2-7S_depth.npy  (6075 KB)
  Saved: ./test/output/MUN-FRL-flight_dataset2-7S_depth_annotated.png  (778 KB)
    Point 1: ( 371,  823)  depth = 1.900 m
    Point 2: (1399,  206)  depth = 2.292 m

============================================================
Done. 1 frame(s) → ./test/output/
  Total inference: 40.8s  |  Avg: 40.85s/frame
  Per frame: *_depth.npy  *_depth_annotated.png  *_colorbar.png  *_meta.json
             *_depth_vis.png  (standalone)
============================================================

```

![输入图片说明](picture/MUN-FRL-flight_dataset2-7S_depth_annotated.png)
运行参数里多给水平视场角（即-- fov_x 127.6）MoGe2-Aerial这次反而表现更准一些了    

```
(aerialmetric) maxi@maxi:~/projects/AerialMetric$ python demo_infer.py       --input ./test/images/MUN-FRL-flight_dataset2-7S.png       --model lora       --checkpoint ./weights/Moge2-Aerial.pt       --device cuda       --fp16       --resize 448       --resolution_level 5   -- fov_x 127.6    --output ./test/output      --save_components  
```

![输入图片说明](picture/MUN-FRL-flight_dataset2-7S_depth_annotated_1.png)  

考虑到MUN-FRL的摄像头视场角较大，畸变较大，所以把图像去畸变后再用MoGe2-Aerial测一下，反而还更差了..
![输入图片说明](picture/MUN-FRL-flight_dataset2-7S_undistorted.png)
```
(aerialmetric) maxi@maxi:~/projects/AerialMetric$ python demo_infer.py       --input ./test/images/MUN-FRL-flight_dataset2-7S_undistorted.png       --model lora       --checkpoint ./weights/Moge2-Aerial.pt       --device cuda       --fp16       --resize 448       --resolution_level 5      --output ./test/output      --save_components

[LoRA Engine] initializing...
   LoRA rank=96, alpha=192
   Intrinsics mode=none
   Loading LoRA weights...
Model loaded in 56.7s

[1/1] MUN-FRL-flight_dataset2-7S_undistorted  (1440x1080)
  Inference: 42.92s  |  depth range: [1.96, 2.74] m
  FoV: x=81.015°  y=65.297°  diag=93.76°  fx=0.6 fy=0.8
  Saved: ./test/output/MUN-FRL-flight_dataset2-7S_undistorted_depth.npy  (6075 KB)
  Saved: ./test/output/MUN-FRL-flight_dataset2-7S_undistorted_depth_annotated.png  (872 KB)
    Point 1: ( 371,  823)  depth = 2.170 m
    Point 2: (1399,  206)  depth = 2.619 m

============================================================
Done. 1 frame(s) → ./test/output/
  Total inference: 42.9s  |  Avg: 42.92s/frame
  Per frame: *_depth.npy  *_depth_annotated.png  *_colorbar.png  *_meta.json
             *_depth_vis.png  (standalone)
============================================================

```

![输入图片说明](picture/MUN-FRL-flight_dataset2-7S_undistorted_depth_annotated.png)


然后再用Metric3d v2估计下此图像(没有去畸变时)，表现也还可以  
```
(metric3d) maxi@maxi:~/projects/Metric3D$ python infer_image_2.py /home/maxi/MUN-FRL-flight_dataset2-7S.png --fx 854.383024 --fy 853.285954 --cx 780.324522 --cy 520.690672
GPU: NVIDIA GeForce GTX 1060

========== Input Image ==========
Image: /home/maxi/MUN-FRL-flight_dataset2-7S.png
Resolution: 1440 x 1080

========== Camera Intrinsics ==========
fx: 854.383024
fy: 853.285954
cx: 780.324522
cy: 520.690672

========== Model Loading ==========
Model: metric3d_vit_large
Weight: /home/maxi/projects/Metric3D/weight/metric_depth_vit_large_800k.pth
Blocksparse is not available: the current GPU does not expose Tensor cores
Model loaded successfully!
===================================

========== Preprocessing ==========
Resize scale: 0.5703703703703704
Resized image: 821 x 616
Model input size: (616, 1064)
Padding top: 0
Padding bottom: 0
Padding left: 121
Padding right: 122
Resized fx: 487.31476183703705
Resized fy: 486.6890256148148
Padded cx: 566.0739866222223
Padded cy: 296.98653143703706
Depth scale: 0.48731476183703704

Running inference...

========== Inference ==========
Model: metric3d_vit_large
Inference time: 30.168231964111328 seconds
Inference FPS: 0.033147451305387
Peak GPU memory: 2371.62 MiB

Output filename prefix: MUN-FRL-flight_dataset2-7S_vit_large

========== Results ==========
Model: metric3d_vit_large
Depth shape: (1080, 1440)
Depth mean: 0.52746546 m
Depth median: 0.507293 m
Depth min: 0.46895042 m
Depth max: 1.4662397 m
Center depth: 0.4834482 m
Valid pixels: 1555200

========== Saved Files ==========
output/MUN-FRL-flight_dataset2-7S_vit_large_depth.npy
output/MUN-FRL-flight_dataset2-7S_vit_large_depth_mm.png
output/MUN-FRL-flight_dataset2-7S_vit_large_depth_vis.png

Output directory: output
=================================

```
![输入图片说明](picture/MUN-FRL-flight_dataset2-7S_vit_large_depth_vis.png)

再让Metric3d v2估计一下去畸变后的图像，似乎还变差了点... 
```
(metric3d) maxi@maxi:~/projects/Metric3D$ python infer_image_2.py /home/maxi/MUN-FRL-flight_dataset2-7S_undistorted.png --fx 854.383024 --fy 853.285954 --cx 780.324522 --cy 520.690672
GPU: NVIDIA GeForce GTX 1060

========== Input Image ==========
Image: /home/maxi/MUN-FRL-flight_dataset2-7S_undistorted.png
Resolution: 1440 x 1080

========== Camera Intrinsics ==========
fx: 854.383024
fy: 853.285954
cx: 780.324522
cy: 520.690672

========== Model Loading ==========
Model: metric3d_vit_large
Weight: /home/maxi/projects/Metric3D/weight/metric_depth_vit_large_800k.pth
Blocksparse is not available: the current GPU does not expose Tensor cores
Model loaded successfully!
===================================

========== Preprocessing ==========
Resize scale: 0.5703703703703704
Resized image: 821 x 616
Model input size: (616, 1064)
Padding top: 0
Padding bottom: 0
Padding left: 121
Padding right: 122
Resized fx: 487.31476183703705
Resized fy: 486.6890256148148
Padded cx: 566.0739866222223
Padded cy: 296.98653143703706
Depth scale: 0.48731476183703704

Running inference...

========== Inference ==========
Model: metric3d_vit_large
Inference time: 30.691853761672974 seconds
Inference FPS: 0.03258193551178615
Peak GPU memory: 2371.62 MiB

Output filename prefix: MUN-FRL-flight_dataset2-7S_undistorted_vit_large

========== Results ==========
Model: metric3d_vit_large
Depth shape: (1080, 1440)
Depth mean: 0.7261674 m
Depth median: 0.7230418 m
Depth min: 0.60639477 m
Depth max: 0.90636855 m
Center depth: 0.7310921 m
Valid pixels: 1555200

========== Saved Files ==========
output/MUN-FRL-flight_dataset2-7S_undistorted_vit_large_depth.npy
output/MUN-FRL-flight_dataset2-7S_undistorted_vit_large_depth_mm.png
output/MUN-FRL-flight_dataset2-7S_undistorted_vit_large_depth_vis.png

Output directory: output
=================================

```
![输入图片说明](picture/MUN-FRL-flight_dataset2-7S_undistorted_vit_large_depth_vis.png)


## 我一些运行环境信息
较老的一台笔记本，仅供参考..    
CPU： Intel Core i5-8300H  
GPU： NVIDIA GeForce GTX 1060    
GPU显存：6G    
NVIDIA 驱动： 470.256.02    
CUDA版本： 11.4  
系统：ubuntu20.04  
对于Metric3d v2： 
Python 3.8   
PyTorch和torchvision版本：pip install torch==2.0.1+cu118 torchvision==0.15.2+cu118 --index-url https://download.pytorch.org/whl/cu118      
对于MoGe2-Aerial：  
Python 3.10   
PyTorch和torchvision版本：pip install torch==2.3.0+cu118 torchvision==0.18.0+cu118 --index-url https://download.pytorch.org/whl/cu118   

