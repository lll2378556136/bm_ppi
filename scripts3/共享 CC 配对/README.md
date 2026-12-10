# 原始数据筛选、共享 CC 配对

读取最长代表蛋白 FASTA 和 UniProt CC 注释，剔除含 X 的序列并建立共享 CC 的母蛋白边。

| 脚本副本 | 用途 | 原项目相对路径 |
|---|---|---|
| `uniprot_cc_spatial_compatibility.py` | 主入口，使用 --exclude-x | `bm_ppi/uniprot_cc_spatial_compatibility.py` |
| `uniprot_cc_mapping.py` | 上游 UniProt 注释与蛋白 ID 映射 | `bm_ppi/uniprot_cc_mapping.py` |
| `依赖/config.py` | 共享项目路径配置 | `bm_ppi/config.py` |

## 原项目运行记录

- pixi run --frozen python -m bm_ppi.uniprot_cc_spatial_compatibility --exclude-x --output-dir <新输出目录>
