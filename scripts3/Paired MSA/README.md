# Paired MSA

从全量候选准备输入分块，构建可复用的比对数据，按物种和来源归档，再按配对 ID 还原 A3M。

| 脚本副本 | 用途 | 原项目相对路径 |
|---|---|---|
| `prepare.slurm` | 正式准备、投影及归档作业入口 | `data/interim/paired_msa_v1/cc4470_source_taxid_full_v1/code/prepare.slurm` |
| `profile.slurm` | 正式准备、投影及归档作业入口 | `data/interim/paired_msa_v1/cc4470_source_taxid_full_v1/code/profile.slurm` |
| `assemble.slurm` | 正式准备、投影及归档作业入口 | `data/interim/paired_msa_v1/cc4470_source_taxid_full_v1/code/assemble.slurm` |
| `prepare_full.py` | 正式准备、投影、归档及提取源码 | `data/interim/paired_msa_v1/cc4470_source_taxid_full_v1/code/prepare_full.py` |
| `build_profiles.py` | 正式准备、投影、归档及提取源码 | `data/interim/paired_msa_v1/cc4470_source_taxid_full_v1/code/build_profiles.py` |
| `assemble_store.py` | 正式准备、投影、归档及提取源码 | `data/interim/paired_msa_v1/cc4470_source_taxid_full_v1/code/assemble_store.py` |
| `extract_a3m.py` | 正式准备、投影、归档及提取源码 | `data/interim/paired_msa_v1/cc4470_source_taxid_full_v1/code/extract_a3m.py` |
| `pair_shard.cpp` | 配对归档程序的 C++ 源码 | `data/interim/paired_msa_v1/cc4470_source_taxid_full_v1/code/pair_shard.cpp` |
| `validate_prefix.slurm` | 前 45 块正式验收，作业 19587 | `data/interim/paired_msa_v1/cc4470_source_taxid_full_v1/code/validate_prefix.slurm` |
| `validate_prefix.py` | 前 45 块正式验收，作业 19587 | `data/interim/paired_msa_v1/cc4470_source_taxid_full_v1/code/validate_prefix.py` |
| `依赖/paired_source_taxid_pilot.py` | 千对试跑实现，正式投影入口调用其中的函数 | `scratch/cc4470_source_taxid_pmsa_pilot1000_v1/paired_source_taxid_pilot.py` |
| `依赖/measure_depth_updated.py` | 投影、标准化及表格函数 | `data/interim/long_protein_compression/cc4481_v1/colabfold_web_a3m_supplement_v1/uniref_taxid_review_v2/measure_depth_updated.py` |
| `TaxID注释/环境库/annotate_local.py` | 环境库 TaxID 核验与上游准备 | `data/interim/long_protein_compression/cc4481_v1/environment_taxid_backfill_v1/annotate_local.py` |
| `TaxID注释/环境库/fetch_ena.py` | 环境库 TaxID 核验与上游准备 | `data/interim/long_protein_compression/cc4481_v1/environment_taxid_backfill_v1/fetch_ena.py` |
| `TaxID注释/环境库/fetch_public.py` | 环境库 TaxID 核验与上游准备 | `data/interim/long_protein_compression/cc4481_v1/environment_taxid_backfill_v1/fetch_public.py` |
| `TaxID注释/环境库/merge_public.py` | 环境库 TaxID 核验与上游准备 | `data/interim/long_protein_compression/cc4481_v1/environment_taxid_backfill_v1/merge_public.py` |
| `TaxID注释/环境库/run_annotate.slurm` | 环境库 TaxID 核验与上游准备 | `data/interim/long_protein_compression/cc4481_v1/environment_taxid_backfill_v1/run_annotate.slurm` |
| `TaxID注释/环境库/run_environment_headers.slurm` | 环境库 TaxID 核验与上游准备 | `data/interim/long_protein_compression/cc4481_v1/environment_taxid_backfill_v1/run_environment_headers.slurm` |
| `TaxID注释/环境库/run_extract.slurm` | 环境库 TaxID 核验与上游准备 | `data/interim/long_protein_compression/cc4481_v1/environment_taxid_backfill_v1/run_extract.slurm` |
| `TaxID注释/环境库/run_merge_public.slurm` | 环境库 TaxID 核验与上游准备 | `data/interim/long_protein_compression/cc4481_v1/environment_taxid_backfill_v1/run_merge_public.slurm` |
| `TaxID注释/环境库/run_uniref_reference.slurm` | 环境库 TaxID 核验与上游准备 | `data/interim/long_protein_compression/cc4481_v1/environment_taxid_backfill_v1/run_uniref_reference.slurm` |
| `TaxID注释/网页补跑/annotate_web.py` | 网页补跑 A3M 的来源和 TaxID 整合 | `data/interim/long_protein_compression/cc4481_v1/colabfold_web_a3m_supplement_v1/annotate_web.py` |
| `TaxID注释/网页补跑/extract_web.py` | 网页补跑 A3M 的来源和 TaxID 整合 | `data/interim/long_protein_compression/cc4481_v1/colabfold_web_a3m_supplement_v1/extract_web.py` |
| `TaxID注释/网页补跑/run_web_annotation.slurm` | 网页补跑 A3M 的来源和 TaxID 整合 | `data/interim/long_protein_compression/cc4481_v1/colabfold_web_a3m_supplement_v1/run_web_annotation.slurm` |
| `TaxID注释/网页补跑/run_web_references.slurm` | 网页补跑 A3M 的来源和 TaxID 整合 | `data/interim/long_protein_compression/cc4481_v1/colabfold_web_a3m_supplement_v1/run_web_references.slurm` |
| `TaxID注释/UniRef30/repair_uniref_taxids.py` | UniRef30 TaxID 核验 | `data/interim/long_protein_compression/cc4481_v1/colabfold_web_a3m_supplement_v1/uniref_taxid_review_v2/repair_uniref_taxids.py` |
| `TaxID注释/UniRef30/run_uniref_review.slurm` | UniRef30 TaxID 核验 | `data/interim/long_protein_compression/cc4481_v1/colabfold_web_a3m_supplement_v1/uniref_taxid_review_v2/run_uniref_review.slurm` |
