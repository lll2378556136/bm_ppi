# 蛋白压缩

三批正式压缩共用 audit 与 compress 实现，输出压缩序列和坐标映射。

| 脚本副本 | 用途 | 原项目相对路径 |
|---|---|---|
| `long_protein_compression.py` | 压缩算法及审计入口 | `bm_ppi/long_protein_compression.py` |
| `run_cc4481_compression.slurm` | 历史主批入口，作业 11226 | `scripts/run_cc4481_compression.slurm` |
| `af3_rerun11_compression.sbatch` | AF3 补跑入口，作业 19548 | `scratch/af3_rerun11_compression.sbatch` |
| `cc4470_pending435_20261206_v1/run.slurm` | 435 条待补批次入口，作业 19555 | `data/interim/long_protein_compression/cc4470_pending435_20261206_v1/run.slurm` |
| `validate_partner_compression.py` | 压缩验收 | `scripts/validate_partner_compression.py` |
| `sequence_integrity.py` | 残基和坐标映射完整性校验 | `bm_ppi/sequence_integrity.py` |
| `依赖/msa_conservation.py` | 压缩或完整性校验的代码依赖 | `bm_ppi/msa_conservation.py` |
| `依赖/cc_pairs_length_filter.py` | 压缩或完整性校验的代码依赖 | `bm_ppi/cc_pairs_length_filter.py` |
| `依赖/domain_integrity_audit.py` | 压缩或完整性校验的代码依赖 | `bm_ppi/domain_integrity_audit.py` |
| `依赖/domain_integrity_metrics.py` | 压缩或完整性校验的代码依赖 | `bm_ppi/domain_integrity_metrics.py` |
| `依赖/segment_compressed_proteins.py` | 压缩或完整性校验的代码依赖 | `bm_ppi/segment_compressed_proteins.py` |
