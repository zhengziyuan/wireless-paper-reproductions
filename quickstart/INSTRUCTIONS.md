# Six numerical examples · 六篇论文独立求解

这是从 [wireless-paper-reproductions](https://github.com/zhengziyuan/wireless-paper-reproductions) 提取的最小运行包。六个例子共用 61 份求解与辅助脚本和 7 份数值输入。多星协作与滑动通信两例只需代码。包里没有发行曲线、优化后的结果表、旧图或论文原图。每个例子都会启动求解，样本数和预算按小例子设置。对整幅图的结论请看[完整实验](https://github.com/zhengziyuan/wireless-paper-reproductions/blob/main/replay/coverage/RECOMPUTED.zh.md)。

## 运行

先解压，准备好 Python 3.12，进入含本文件和 `replay` 文件夹的 `six-examples` 目录。在命令行执行以下四条命令。安装依赖后可以离线运行。

~~~sh
python -m pip install -r replay/requirements.txt
python -B replay/independent_examples.py --check-files
python -B replay/independent_examples.py --output six-solves
python -B report.py six-solves results.html
~~~

在浏览器中打开本地 `results.html`。脚本从本次的 `result.json` 和 `summary.json` 中取数，检查输入文件摘要、最弱用户和效用等关系，再生成独立网页。它不联网，不读取已发表曲线。网页内的文档链接指向 GitHub。生成报告也可在求解结束后单独执行。

只做多星协作可以运行 `python -B replay/independent_examples.py --paper cooperative-satcom --output one-solve`，再用 `python -B report.py one-solve satellite.html` 查看逐用户结果。每次执行要选择新的输出目录。程序校验文件清单，为每篇建立单独目录并检查实际读取的输入。在 `six-solves/summary.json` 中查看版本和耗时，在各篇的 `result.json` 中查看 `example` 与 `dependencies`。这些检查只覆盖 Python 层可见的操作。

| 文件夹 | 计算内容 | 可以核查的输出 |
|---|---|---|
| hotspot-satcom | 统计信道的场景 13，最低服务和瞬时六热点 | 可行性条件与各项速率 |
| cooperative-satcom | 图 4 的一个点，50 W 每星，6 人 | 每个方案下逐用户 SINR 和最弱者 |
| two-timescale-ma | 图 5 的两组慢几何和配对散射 | 移动前后的速率与功率误差 |
| rotatable-isac | 相同信道下联合选择波束、相位和姿态 | 效用与通信、感知分项 |
| mis-communications | 两层的共同相位和各用户位移 | 固定与滑动的最小 SNR |
| mis-sensing | 九目标的相位与停点选取 | 最低 SINR、停点及停止检查 |

## Running the examples

Extract this archive and run the commands above from the `six-examples` folder with CPython 3.12. The first command installs NumPy and SciPy. Each experiment receives a fresh working directory containing only its listed sources and initial inputs. No optimization results, saved figures or commercial solvers are supplied. Inspect `six-solves/<paper>/result.json` after the run. Open `results.html` locally. The last command checks the copied input files against this run's digests and renders plots and tables from your own results. It can also display a single study. Use a new output directory and a different HTML file for each repetition. See the [example guide](https://github.com/zhengziyuan/wireless-paper-reproductions/blob/main/replay/EXAMPLES.md) for the exact budgets. Nonconvex results can differ across numerical libraries.

The [MIT license](LICENSE) applies to original reproduction code the owner can license. The article text, original artwork, third-party dependencies and other third-party materials are outside this grant. See the [six paper references](https://github.com/zhengziyuan/wireless-paper-reproductions/blob/main/references.bib).
