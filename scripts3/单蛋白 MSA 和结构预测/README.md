# 单蛋白 MSA 和结构预测

从全长蛋白出发，用 ColabFold 搜索得到单体 A3M，再预测单体结构和 PAE。

| 脚本副本 | 用途 | 原项目相对路径 |
|---|---|---|
| `colabfold_search.slurm` | 单体搜索作业入口 | `scripts/colabfold_search.slurm` |
| `colabfold_search_with_taxonomy.py` | 搜索、A3M 和带分类信息命中表导出 | `scripts/colabfold_search_with_taxonomy.py` |
| `colabfold_batch.slurm` | 全量单体结构预测入口 | `scripts/colabfold_batch.slurm` |
