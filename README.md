# BCI-Learning-Materials

> 脑机接口（Brain-Computer Interface, BCI）基础理论持续学习与深度笔记仓库。  
> 坚持每日聚焦一个核心知识点，结合权威经典文献、生物物理推导、3D 解剖/物理图解与数值仿真，系统构建扎实的 BCI 理论体系。

---

## 目录结构

```text
BCI-Learning-Materials/
├── README.md                                  # 仓库总览与每日学习日志
├── notes/                                     # 核心专题深度教程（Markdown）
│   └── 01_brain_anatomy_and_signal_propagation.md
├── assets/                                    # 3D 脑解剖绘图、物理示意图与仿真图表
│   └── 01_brain_anatomy_and_signal_propagation/
│       ├── fig1_3d_brain_lobes_and_bci_cortex.jpg
│       ├── fig2_3d_subcortical_and_head_layers.jpg
│       ├── fig3_3d_pyramidal_dipole_to_electrode.jpg
│       └── fig4_biophysics_ap_epsp_and_volume_conduction.png
└── scripts/                                   # 可复现的生物物理/信号处理 Python 仿真脚本
    └── 01_biophysics_simulation.py
```

---

## 学习日志（Study Log）

| 编号 | 日期 | 主题 | 核心内容 | 文档链接 | 配套代码 |
| :---: | :---: | :--- | :--- | :---: | :---: |
| 01 | 2026-12-07 | 人脑结构与神经电信号产生及传播至电极全过程 | 3D 宏观脑叶与 Brodmann 分区、颅脑 7 层屏障与深部核团、皮层 6 层构筑与开放场偶极子、Nernst/GHK/Hodgkin–Huxley 方程、EPSP vs AP 群体叠加、准静态容积传导（4 层球头模型）、电极—电解质界面电化学换能 | [01_brain_anatomy_and_signal_propagation.md](notes/01_brain_anatomy_and_signal_propagation.md) | [01_biophysics_simulation.py](scripts/01_biophysics_simulation.py) |

---

## 笔记编写原则

1. **文献溯源**：核心解剖结论、物理方程与实测参数均标注权威原始文献与 DOI，便于进一步精读原文。
2. **多尺度贯通**：注重从分子/离子通道（nm）→ 神经元/突触（μm）→ 皮层功能柱（mm）→ 颅脑容积导体与电极（cm）的跨尺度因果链条。
3. **图文与仿真结合**：配合 3D 解剖/物理示意图与可复现 Python 数值仿真脚本，将抽象方程转化为直观物理图像。
4. **持续迭代**：针对学习过程中产生的追问与延伸讨论，持续在对应章节中无缝补充完善。
