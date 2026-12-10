# DCA

正式批跑从 Paired MSA 归档按需重建、HHfilter90 和编码，再调用 M5.3 评分。

| 脚本副本 | 用途 | 原项目相对路径 |
|---|---|---|
| `plan.slurm` | 正式分批、数组提交及批跑入口 | `scratch/cc4470_dca_prefix45_batches_v1/plan.slurm` |
| `batch.slurm` | 正式分批、数组提交及批跑入口 | `scratch/cc4470_dca_prefix45_batches_v1/batch.slurm` |
| `prefix45_dca.py` | 正式分批、数组提交及批跑入口 | `scratch/cc4470_dca_prefix45_batches_v1/prefix45_dca.py` |
| `dca_m53.py` | M5.3 评分核心 | `scripts/dca_m53_pipeline/dca_m53.py` |
| `run_dca_screen.py` | 预编码 NPZ 评分入口，正式批跑复用其 GPU 限制检查 | `scripts/dca_m53_pipeline/run_dca_screen.py` |
| `prepare_dca_inputs.py` | 对齐读取及 DCA 输入检查 | `scripts/prepare_dca_inputs.py` |
| `encode_dca_msa.py` | 整数编码和 NPZ 工具 | `scripts/encode_dca_msa.py` |
| `tests/test_dca_screen.py` | M5.3 回归测试 | `scripts/dca_m53_pipeline/test_dca_screen.py` |

## 原项目运行记录

- 正式数组作业 19691 使用原始位置的 scratch/cc4470_dca_prefix45_batches_v1/batch.slurm 和 prefix45_dca.py。
