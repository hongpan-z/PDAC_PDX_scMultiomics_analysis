# ============================================================
# Source doc : workflow/self_multimodal_analysis.md
# Section    : Creating an ArchRproject
# Code block : 5 of 26
# Generated from workflow documentation; see RUN_ORDER.md for order.
# ============================================================
proj <- ArchRProject(
  ArrowFiles = ArrowFiles, 
  outputDirectory = "395M_human_ATAC",
  copyArrows = TRUE #This is recommened so that you maintain an unaltered copy for later usage.
)

getAvailableMatrices(proj)

proj <- filterDoublets(ArchRProj = proj)

proj

Cdata <- getCellColData(ArchRProj = proj, select = NULL, drop = FALSE)
summary(Cdata@listData$nFrags)

#save and load ArchRporject
#To easily save an ArchRProject for later use or for sharing with collaborators, we use the saveArchRProject() function. This copies the current ArchRProject object and all of the Arrow files to a specified directory. If we don’t specify an output directory (as below), saveArchRProject() uses the output directory that we specified upon creation of our ArchRProject. In this case that is the folder “HemeTutorial”.
proj <- saveArchRProject(ArchRProj = proj)
#When we are ready to load this saved ArchRProject we use the loadArchRProject() object and provide the path to the folder containing the saved ArchRProject object.
proj <- loadArchRProject(path = "395M_human_ATAC")
