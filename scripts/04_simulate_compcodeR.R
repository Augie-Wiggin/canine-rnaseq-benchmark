# This script creates one pilot RNA-seq dataset with compcodeR.
# The simulated data include known differentially expressed genes.
# These pilot data are separate from the final accuracy benchmark.

# Load compcodeR.
library(compcodeR)

# Use a fixed seed so the pilot dataset can be regenerated.
set.seed(123)

# Generate one simulated dataset.
pilot_data <- generateSyntheticData(
  dataset = "pilot_n7",
  n.vars = 1000,
  samples.per.cond = 7,
  n.diffexp = 100,
  repl.id = 1,
  seqdepth = 1e7,
  fraction.upregulated = 0.5,
  between.group.diffdisp = FALSE,
  filter.threshold.total = 1,
  filter.threshold.mediancpm = 0,
  fraction.non.overdispersed = 0,
  output.file = "data/compcodeR_pilot_dataset.rds"
)

# A compData object stores different parts of the simulation
# in separate slots. Show the names of those slots.
print(slotNames(pilot_data))

# Check the number of genes and samples.
print(dim(pilot_data@count.matrix))

# Check the number of samples in each simulated group.
print(table(pilot_data@sample.annotations$condition))

# Identify and count the genes labeled as differentially expressed.
true_de <- pilot_data@variable.annotations$differential.expression == 1
print(sum(true_de))

# Display the names of the first few known DE genes.
print(head(rownames(pilot_data@count.matrix)[true_de]))

# Display the first few rows of the count matrix.
print(head(pilot_data@count.matrix))

# Check whether the compData object is valid.
print(check_compData(pilot_data))