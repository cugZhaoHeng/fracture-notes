# 01　从净压力算出一格缝宽

**先记住两个宽度。** 画截面用中心最大宽度，算储液量用高度平均宽度。两者都指两壁之间的全宽。

![PKN 裂缝的不同观察方向](pkn/pkn_views.png)

## 沿哪个方向看

裂缝沿 X 轴向前，沿 Y 轴张开，Z 轴竖直。固定一个 x，沿 X 看 Y–Z 截面，才会看到 PKN 假定的椭圆。沿 Z 俯视看到的轮廓还取决于沿程压力。

## 从压力到中心宽度

取压应力为正。缝内液压 42 MPa，法向地应力 40 MPa，撑开岩石的净压力为 $p_n=42-40=2$ MPa。平面应变模量为 $E'=E/(1-\nu^2)=32$ GPa。

把截面近似为无限弹性体内均匀受压的裂纹。令半高 $a=H/2$，引用平面应变裂纹开度解，记局部开度为 $b$。

$$b(z)=\frac{4p_n}{E'}\sqrt{a^2-z^2},\qquad b(0)=\frac{2Hp_n}{E'}.$$

代入 $H=20$ m 得 $b(0)=0.0025$ m。拖动下方滑块，观察净压力翻倍时椭圆如何变化。

<!--diagram-->

## 从面积到平均宽度

椭圆的两条半轴为 $H/2$ 和 $b(0)/2$。用面积除以高度，得到后七课一直使用的 $w$。

$$A=\frac{\pi H b(0)}4,\qquad w=\frac AH=\frac{\pi Hp_n}{2E'}=1.9635\ \mathrm{mm}.$$

![同一截面两壁位置和局部开度](pkn/lesson_01_width.png)

**自己验算**　长度 2.5 m 的一格可容纳多少液体？

<details><summary>展开答案</summary>H × w × Δx = 0.09817 m³，约 98.17 L。若直接用最大宽度，会算成 125 L，高估约 27.3%。</details>

## 复算与延伸阅读

[本课源码](pkn/lesson_01_width.py)　[下载完整工程](pkn-course.zip)　[回到八课总览](pkn.html)

解压后进入 pkn 文件夹，运行 `python lesson_01_width.py`。

[完整开度推导](width.html) · [PKN 弹性关系式（10）至（11）](https://upcommons.upc.edu/server/api/core/bitstreams/34e4d369-5424-414f-8238-db821fb920fb/content#page=6) · [Dontsov（2021）定高水力裂缝分析](https://arxiv.org/pdf/2110.13088)
