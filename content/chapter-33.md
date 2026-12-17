# 非线性迭代与时间步回退

一个入口单元持续进液，同时通过一条随开度增大的通道泄出。令无量纲储量为 $b$，出流为 $b^3$。这相当于固定压差、允许通道宽度变化的简化单元，可用来区分时间步误差和非线性残差。

## 从后向欧拉到 Newton 迭代

用新时刻的出流计算净储量，得到

$$R(b)=b-b_n-\Delta t(Q-b^3)=0.$$

若直接将右端旧猜测代回，得到 Picard 迭代 $b^{k+1}=b_n+\Delta t(Q-(b^k)^3)$。其导数绝对值 $3\Delta t b^2$ 过大时会振荡。Newton 法线性化残差，求出更新量

$$\delta b=-\frac{R(b)}{1+3\Delta t b^2}.$$

## 什么情况下拒绝这一步

若候选宽度为负或残差变大，先缩短迭代步。达到最大迭代次数仍未收敛，则恢复旧状态，减小物理时间步后重算。不能保留失败试算新增的裂缝、进砂量或首次滤失时间。

## 用 Python 复算

~~~python
def advance(old, dt, Q):
    b = old
    def R(x):
        return x-old-dt*(Q-x**3)
    for _ in range(30):
        if abs(R(b)) < 1e-11:
            return b
        step = -R(b)/(1+3*dt*b*b)
        for j in range(20):
            trial = b+step*0.5**j
            if trial >= 0 and abs(R(trial)) < abs(R(b)):
                b = trial
                break
        else:
            raise ArithmeticError("reject step")
    raise ArithmeticError("reduce dt")

for n in (1, 4, 16, 64):
    x = 0.2
    for _ in range(n):
        x = advance(x, 1/n, 2)
    print(n, x)
~~~

四次均积分到同一时间。即使每个子步残差都小于指定容限，最终值仍随时间步变化。应同时做时间步收敛和非线性收敛检查。
