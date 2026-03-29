# Configure the Renviron.site file in the R.home directory /etc folder to include the line:
# RETICULATE_PYTHON="C:/Users/kkomurov/AppData/Local/r-miniconda/envs/r-reticulate/python.exe"
# Without it the reticulate package loads the wrong python, and that creates problems 
# Save and Restart R
library(reticulate)
library(data.table)
use_condaenv("r-reticulate")
sci <- import("scipy")
rdk <- import("rdkit")

chem <- import("rdkit.Chem")
draw <- import("rdkit.Chem.Draw")
allchem <- import("rdkit.Chem.AllChem")

smaps <- import("rdkit.Chem.Draw.SimilarityMaps")
smiles <- fread(file.choose(), header = F, data.table = F)
smiles <- smiles$V1

mols <- sapply(smiles, chem$MolFromSmiles)


plot_mol <- function(mol, smiles = T, ...){
  if(smiles) mol <- chem$MolFromSmiles(mol)
  f <- fs::path(smiles, ext = "png")
  draw$MolToFile(mol, f)
  im <- imager::load.image(f)
  plot(im,  axes = F, ...)
}

