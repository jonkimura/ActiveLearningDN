prep_ligands_meeko <- function(smiles, folder){
  pligs <- sapply(smiles, function(x){
    lig <- rdk$Chem$MolFromSmiles(x)
    plig <- rdk$Chem$AddHs(lig)
  })
  
  mprep <- meeko$MoleculePreparation()
  result <- list()
  for(i in 1:length(pligs)){
    rdk$Chem$AllChem$EmbedMolecule(pligs[[i]])
    mm <- mprep$prepare(pligs[[i]])
    if(!missing(folder)){
      mprep$write_pdbqt_file(paste0(folder, "/", names(smiles)[i], ".pdbqt"), mm)
    }
    result[[i]] <- mm
  }
  names(result) <- names(smiles)
  return(result)
}

plot_mol <- function(mol, smiles = T, ...){
  if(smiles) mol <- chem$MolFromSmiles(mol)
  f <- fs::path(smiles, ext = "png")
  draw$MolToFile(mol, f)
  im <- imager::load.image(f)
  plot(im,  axes = F, ...)
}

plot_mols <- function(mols, smiles = T, grid, ref){
  par(mfrow = grid)
  if(smiles){
    mols <- sapply(mols, chem$MolFromSmiles)
    if(!missing(ref)) ref <- chem$MolFromSmiles(ref)
  }
  
  ms <- list()
  for(i in 1:length(mols)) ms[[i]] <- mols[[i]]
  
  if(!missing(ref)){
    allchem$Compute2DCoords(ref)
    for(i in 1:length(ms)){
      if(ms[[i]]$HasSubstructMatch(ref)){
        allchem$GenerateDepictionMatching2DStructure(ms[[i]], ref)
      }
    }
  }
  
  for(i in 1:length(ms)){
    f <- paste0("temp/", i, ".png")
    draw$MolToFile(ms[[i]], f)
    im <- imager::load.image(f)
    plot(im,  axes = F, main = names(mols)[i])
  }
  
}

plot_mols_grid <- function(mols, smiles = T, nrows, ref, size = c(200, 200)){
  if(missing(labels)) labels <- names(mols)
  if(smiles) {
    mols <- sapply(mols, chem$MolFromSmiles)
    ref <- chem$MolFromSmiles(ref)
  }
  
  ms <- list()
  for(i in 1:length(mols)) ms[[i]] <- ms[[i]]
  
  for(i in 1:length(mols)) allchem$Compute2DCoords(ms[[i]])
  
  if(missing(ref)){
    img <- draw$MolsToGridImage(ms, molsPerRow = as.integer(nrows))
    return(img)
  }
}

findMCS <- function(mols, smiles = T){
  if(smiles) mols <- sapply(mols, chem$MolFromSmiles)
  mcs <- import("rdkit.Chem.rdFMCS")
  ms <- list()
  for(i in 1:length(mols)) ms[[i]] <- mols[[i]]
  res <- mcs$FindMCS(ms)
  return(res)
}

read.vina <- function(x, n = 2){
  res <- scan(x, sep = "\n", what = 'c')
  count <- which(startsWith(res, "-----+")) + 1
  as.matrix(read.table(text = paste(res[count:(count+n)], sep = "\n")))
}


get_vina_results <- function(folder, n = 2){
  files <- list.files(folder, "*.txt")
  res <- lapply(files, function(x) {
    t <- read.vina(paste(folder, x, sep = "/"))[1:n,2]
    f <- strsplit(x, split = ".", fixed = T)[[1]][1]
    f <- paste(f, 1:n, sep = "_")
    names(t) <- f
    t
  })
  unlist(res)
}


