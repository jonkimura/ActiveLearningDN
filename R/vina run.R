aa <- prep_ligands_meeko(smiles, "Ligands/PDBQT/Deneme")

for(i in names(aa)){
  args <- c(
    "--config Conf/conf1.txt",
    paste0("--ligand Ligands/PDBQT/Deneme/", i, ".pdbqt"),
    paste0("--out Docking/Deneme/", i, ".pdbqt"),
    paste0("--log Docking/Deneme/", i, ".txt"),
    "--exhaustiveness 8"
  )
  system2("qvina2", args = args, stdout = F)
}

folder <- "Docking/Deneme"

res <- get_vina_results(folder, n = 1)
names(res) <- sapply(names(res), function(x) strsplit(x, split = "_", fixed = T)[[1]][1])

plot_mols(mols, smiles = F, grid = c(3,6))

common_str <- findMCS(mols[names(res[res < -8.5])], smiles = F)
plot_mol(chem$MolFromSmarts(common_str$smartsString), smiles = F)
plot_mols(mols[names(res[res < -8.5])], smiles = F, grid = c(2,3))
