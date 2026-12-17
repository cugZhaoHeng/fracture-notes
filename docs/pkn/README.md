# PKN 八课 · 离线实验

无需 Python 即可打开 PKN.html、PKN_06.html、PKN_07.html 和 PKN_08.html。viewer 开头的文件是生成模板。图表和 CSV 是示例运行快照。

在当前目录用 Python 3.10 安装依赖并验证。重新运行会覆盖相应的结果，请先备份自己修改过的输出。

    python -m pip install numpy scipy matplotlib
    python -m unittest discover
    python lesson_01_width.py
    python lesson_02.py
    python lesson_03.py
    python pkn.py
    python lesson_04.py
    python lesson_05.py
    python plot_history_05.py
    python lesson_06.py
    python lesson_07.py
    python lesson_08.py

第六课读取 pump_06.csv，七、八课读取 pump_07.csv。保持列名及单位，后者末段须停泵 10 分钟。图表中文字体以 Windows 为例。算例仅供教学。

[逐课讲解和参考文献](https://cugzhaoheng.github.io/fracture-notes/pkn.html)
