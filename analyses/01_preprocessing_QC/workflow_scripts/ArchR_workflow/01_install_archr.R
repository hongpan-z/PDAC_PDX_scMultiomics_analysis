# ============================================================
# Source doc : workflow/ArchR_workflow.md
# Section    : Install ArchR
# Code block : 1 of 13
# Generated from workflow documentation; see RUN_ORDER.md for order.
# ============================================================
devtools::install_github(
"GreenleafLab/ArchR",
ref="dev_053120",
repos = BiocManager::repositories()
)
library(ArchR)
ArchR::installExtraPackages()
