# 结构域与功能注释

DPAM 处理单体 PDB 和 PAE，InterProScan 处理全长 FASTA。

| 脚本副本 | 用途 | 原项目相对路径 |
|---|---|---|
| `DPAM/prepare_dpam_full.slurm` | DPAM 准备或正式作业入口 | `scripts/prepare_dpam_full.slurm` |
| `DPAM/run_dpam_array.slurm` | DPAM 准备或正式作业入口 | `scripts/run_dpam_array.slurm` |
| `DPAM/run_dpam.slurm` | DPAM 准备或正式作业入口 | `scripts/run_dpam.slurm` |
| `DPAM/prepare_dpam_input.py` | DPAM 输入准备与结果合并 | `bm_ppi/prepare_dpam_input.py` |
| `DPAM/prepare_dpam_chunks.py` | DPAM 输入准备与结果合并 | `bm_ppi/prepare_dpam_chunks.py` |
| `DPAM/merge_dpam_chunks.py` | DPAM 输入准备与结果合并 | `bm_ppi/merge_dpam_chunks.py` |
| `DPAM/dpam_patches/step8_iterative_dali.py` | 运行时挂载的 DPAM step 8 补丁 | `scripts/dpam_patches/step8_iterative_dali.py` |
| `InterProScan/run_interproscan.slurm` | InterProScan 作业入口 | `scripts/run_interproscan.slurm` |
| `InterProScan/prepare_interproscan_input.py` | InterProScan 分批准备与结果合并 | `bm_ppi/prepare_interproscan_input.py` |
| `InterProScan/merge_interproscan.py` | InterProScan 分批准备与结果合并 | `bm_ppi/merge_interproscan.py` |
