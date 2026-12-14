# ============================================================
# Source doc : workflow/self_multimodal_analysis.md
# Section    : Install ArchR
# Code block : 1 of 26
# Generated from workflow documentation; see RUN_ORDER.md for order.
# ============================================================
devtools::install_github(
"GreenleafLab/ArchR",
ref="dev_053120",
repos = BiocManager::repositories()
)
library(ArchR)
ArchR::installExtraPackages()
