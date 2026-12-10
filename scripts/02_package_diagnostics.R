# Show the R version used for this project.
print(R.version.string)

# Load the required packages.
# If a package is not installed, R will show an error here.
library(DESeq2)
library(edgeR)
library(limma)
library(compcodeR)

# Show the installed version of each package.
print(packageVersion("DESeq2"))
print(packageVersion("edgeR"))
print(packageVersion("limma"))
print(packageVersion("compcodeR"))