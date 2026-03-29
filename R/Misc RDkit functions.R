#Calculate Morgan Fingerprint Matrix

mms <- sapply(smiles, chem$MolFromSmiles)
fpmat <- sapply(mms, function(x) allchem$GetMorganFingerprintAsBitVect(x, as.integer(3), as.integer(512)))
fpmat <- sapply(fpmat, function(x) x$ToList())
fpmat <- t(fpmat)
rownames(fpmat) <- mols$`Champ #`


#Find common substructure and draw it

mcs <- import("rdkit.Chem.rdFMCS")
ms <- list()
for(i in 1:length(mms)) ms[[i]] <- mms[[i]]
res <- mcs$FindMCS(ms)
plot_mol(chem$MolFromSmarts(res$smartsString), smiles = F)


#Draw morgan fingerprint bits

bi <- dict()
a <- allchem$GetMorganFingerprintAsBitVect(mms[[1]], as.integer(3), as.integer(512), bitInfo = bi)
p <- draw$DrawMorganBit(mms[[1]], as.integer(names(bi)[34]), bi, useSVG = T)
write(p, file = "temp.svg")
rsvg::rsvg_png("temp.svg", "temp.png", width = 600, height = 600)
plot(imager::load.image("temp.png"), axes = F)
