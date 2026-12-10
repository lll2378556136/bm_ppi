# 蛋白切分

两批历史作业使用同一个参考切分器，汇总后得到 139 条母蛋白的正式切分输出。

| 脚本副本 | 用途 | 原项目相对路径 |
|---|---|---|
| `run_cc4481_reference_segmentation.slurm` | 第一批切分作业及 Python 入口，作业 11247 | `scratch/run_cc4481_reference_segmentation.slurm` |
| `run_cc4481_reference_segmentation.py` | 第一批切分作业及 Python 入口，作业 11247 | `scratch/run_cc4481_reference_segmentation.py` |
| `bm_ppi_af3_rerun11_segmentation.sbatch` | 补跑切分作业及 Python 入口，作业 19549 | `scratch/bm_ppi_af3_rerun11_segmentation.sbatch` |
| `run_af3_rerun11_reference_segmentation.py` | 补跑切分作业及 Python 入口，作业 19549 | `scratch/run_af3_rerun11_reference_segmentation.py` |
| `validate_cc4481_reference_segments.py` | 参考切分坐标及片段验收 | `scratch/validate_cc4481_reference_segments.py` |
| `segment_proteins.py` | 加载 pirna_ppi 参考切分器的适配层 | `bm_ppi/segment_proteins.py` |
| `cc4470_segmented_gt1350_20261206_v1/run.slurm` | 正式汇总和验收，作业 19559 | `data/interim/long_protein_compression/cc4470_segmented_gt1350_20261206_v1/run.slurm` |
| `cc4470_segmented_gt1350_20261206_v1/build_cc4470_segmentation.py` | 正式汇总和验收，作业 19559 | `data/interim/long_protein_compression/cc4470_segmented_gt1350_20261206_v1/build_cc4470_segmentation.py` |
| `参考算法/pirna_ppi/protein_segmenter/__init__.py` | pirna_ppi 参考切分器源码 | `third_party/pirna_ppi/pirna_ppi/protein_segmenter/__init__.py` |
| `参考算法/pirna_ppi/protein_segmenter/cli.py` | pirna_ppi 参考切分器源码 | `third_party/pirna_ppi/pirna_ppi/protein_segmenter/cli.py` |
| `参考算法/pirna_ppi/protein_segmenter/config.py` | pirna_ppi 参考切分器源码 | `third_party/pirna_ppi/pirna_ppi/protein_segmenter/config.py` |
| `参考算法/pirna_ppi/protein_segmenter/core/__init__.py` | pirna_ppi 参考切分器源码 | `third_party/pirna_ppi/pirna_ppi/protein_segmenter/core/__init__.py` |
| `参考算法/pirna_ppi/protein_segmenter/core/contact_calculator.py` | pirna_ppi 参考切分器源码 | `third_party/pirna_ppi/pirna_ppi/protein_segmenter/core/contact_calculator.py` |
| `参考算法/pirna_ppi/protein_segmenter/core/segmenter.py` | pirna_ppi 参考切分器源码 | `third_party/pirna_ppi/pirna_ppi/protein_segmenter/core/segmenter.py` |
| `参考算法/pirna_ppi/protein_segmenter/models.py` | pirna_ppi 参考切分器源码 | `third_party/pirna_ppi/pirna_ppi/protein_segmenter/models.py` |
| `参考算法/pirna_ppi/protein_segmenter/parsers/__init__.py` | pirna_ppi 参考切分器源码 | `third_party/pirna_ppi/pirna_ppi/protein_segmenter/parsers/__init__.py` |
| `参考算法/pirna_ppi/protein_segmenter/parsers/coordinate_map_parser.py` | pirna_ppi 参考切分器源码 | `third_party/pirna_ppi/pirna_ppi/protein_segmenter/parsers/coordinate_map_parser.py` |
| `参考算法/pirna_ppi/protein_segmenter/parsers/domain_parser.py` | pirna_ppi 参考切分器源码 | `third_party/pirna_ppi/pirna_ppi/protein_segmenter/parsers/domain_parser.py` |
| `参考算法/pirna_ppi/protein_segmenter/parsers/fasta_parser.py` | pirna_ppi 参考切分器源码 | `third_party/pirna_ppi/pirna_ppi/protein_segmenter/parsers/fasta_parser.py` |
| `参考算法/pirna_ppi/protein_segmenter/parsers/iprscan_parser.py` | pirna_ppi 参考切分器源码 | `third_party/pirna_ppi/pirna_ppi/protein_segmenter/parsers/iprscan_parser.py` |
| `参考算法/pirna_ppi/protein_segmenter/parsers/pae_parser.py` | pirna_ppi 参考切分器源码 | `third_party/pirna_ppi/pirna_ppi/protein_segmenter/parsers/pae_parser.py` |
| `参考算法/pirna_ppi/protein_segmenter/parsers/pdb_parser.py` | pirna_ppi 参考切分器源码 | `third_party/pirna_ppi/pirna_ppi/protein_segmenter/parsers/pdb_parser.py` |
| `参考算法/pirna_ppi/protein_segmenter/test_compressed_coordinates.py` | 参考实现的测试 | `third_party/pirna_ppi/pirna_ppi/protein_segmenter/test_compressed_coordinates.py` |
| `参考算法/pirna_ppi/protein_segmenter/test_segmenter.py` | 参考实现的测试 | `third_party/pirna_ppi/pirna_ppi/protein_segmenter/test_segmenter.py` |
| `参考算法/pirna_ppi/config.py` | 参考包导入使用的配置 | `third_party/pirna_ppi/pirna_ppi/config.py` |
