# 火法冶炼炉窑多相反应与多场耦合建模

[第（1）项申报正文](研究方法_第1项.md)含标题与标点共275字。按同一口径，三项连同现有总标题、引句和图题约935字。典型炉型选用铜精矿闪速熔炼反应塔。

| 模型卡 | 具体形式 | 默认样例产生的结果 |
| --- | --- | --- |
| [燃烧机理](model_cards/燃烧机理.md) | FeS氧化反应计量式和气膜、界面串联速率式 | 单颗粒的耗氧、产SO₂和放热速率 |
| [几何结构](model_cards/几何结构.md) | 带分区边界的参数化三维塔体 | `.geo` 几何和 `.msh` 网格 |
| [数据模型](model_cards/数据模型.md) | 按矿样建立的分段线性插值 | 指定氧浓度下的落管炉火焰表观温度 |
| [演化行为](model_cards/演化行为.md) | 轴向位置、速度、颗粒温度和转化率的状态方程 | 颗粒从塔顶到塔底的轨迹、温度、转化率和停留时间 |

几何模型提供反应塔计算域和塔高。演化模型沿给定的轴向气相剖面推进颗粒，并在每步调用机理模型更新反应热和转化率。数据模型提供实验落管炉的火焰表观温度。四张模型卡的 YAML 头部遵循 [JSON Schema](model_schema.json)，包含输入输出、单位、参数、状态、工况、约束、包内文件、依赖及文献位置。

## Jupyter 模型库演示

[打开中文笔记本](furnace_demo.ipynb)查看机理计算、元模型校验、统一封装和知识图谱选型。笔记本从图谱查询单颗粒演化模型，调用已封装的求解器计算 80 μm 和 60 μm 颗粒在同一反应塔中的温度和 FeS 转化率。

在模型包根目录打开 PowerShell。本机已有 `furnace-sub1`。在新机器上按 [环境清单](environment.yml) 创建环境。以下 Windows 命令显式使用 conda-forge 和 Gmsh 的 PyPI wheel。

```powershell
conda create --name furnace-sub1 --override-channels --channel conda-forge --strict-channel-priority python=3.11.18 numpy=2.4.6 scipy=1.17.1 pyyaml=6.0.3 matplotlib-base=3.11.2 jsonschema=4.26.0 networkx=3.6.1 jupyterlab=4.6.6 ipykernel=7.4.0 nbformat=5.11.1 nbconvert=7.17.2 pip
conda run -n furnace-sub1 python -m pip --isolated install --index-url https://pypi.org/simple --no-deps gmsh==4.15.2
```

通过已有环境启动 JupyterLab。

```powershell
conda run --no-capture-output -n furnace-sub1 jupyter lab .\furnace_demo.ipynb
```

也可以用新内核整本重算并将输出保存到笔记本。

```powershell
conda run --no-capture-output -n furnace-sub1 python -m nbconvert --to notebook --execute --ExecutePreprocessor.kernel_name=python3 --inplace .\furnace_demo.ipynb
```

笔记本通过 `ModelLibrary.run_model(model_id, inputs)` 调用四类模型。`inputs` 接收模型卡的输入端口及有默认值的可调参数，数值按卡上单位传入。返回字典提供模型版本、实际生效的输入、数值结果及文件。每次成功运行都在 `outputs/demo` 中创建独立子目录，子目录下的 `run.json` 记录模型和依赖版本、输入、包内资源和相对产物路径。`outputs/demo/model_graph.json` 可用 NetworkX 的 `node_link_graph(..., edges="edges")` 读取本次演示的图谱。

用 `conda run -n furnace-sub1 python .\src\package_demo.py` 可重建可解压模型包 `outputs/furnace_model_package.zip`。压缩包含笔记本、模型卡、Schema、代码、数据及环境清单。解压后执行笔记本即可生成网格、轨迹和相应的运行记录。

## 单独运行四类小样

本机已创建 `furnace-sub1`。在项目目录运行以下命令，四类小样及验收共用一个入口。

```powershell
conda run --no-capture-output -n furnace-sub1 python .\src\run_examples.py
```

若 PowerShell 未初始化 Conda，使用本机 Miniconda 的完整路径。

```powershell
$furnaceConda = Join-Path $env:USERPROFILE 'miniconda3\Scripts\conda.exe'
& $furnaceConda run --no-capture-output -n furnace-sub1 python .\src\run_examples.py
```

## 样例产物

- [四类模型总览](outputs/model_preview.png)展示反应放热曲线、炉体截面与喷口、实验数据插值和颗粒状态演化。
- [反应塔几何](outputs/reaction_shaft.geo)的文件开头列出可编辑尺寸与网格参数，[三维网格](outputs/reaction_shaft.msh)可在 Gmsh 中直接加载。
- [颗粒轨迹](outputs/particle_trajectory.csv)记录从塔顶入射到塔底事件的仿真时间步。
- [验收结果](outputs/verification.json)给出元素守恒、网格标签、公开数据回算、时间步收敛及工业颗粒测温参照。

塔高、塔径和火焰温度原表来自公开论文。喷口半径、反应速率常数和轴向气相剖面为演示设定。工业精度须结合配准的炉体、给料、气相和辐射边界及颗粒温度观测复核。
