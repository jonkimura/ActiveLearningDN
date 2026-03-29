py_install("meeko", pip = T)

meeko <- import("meeko")
paxlovid = 'CC1(C2C1C(N(C2)C(=O)C(C(C)(C)C)NC(=O)C(F)(F)F)C(=O)NC(CC3CCNC3=O)C#N)C'

lig <- rdk$Chem$MolFromSmiles(paxlovid)
plig <- rdk$Chem$AddHs(lig)
rdk$Chem$AllChem$EmbedMolecule(plig)

mprep <- meeko$MoleculePreparation()
mm <- mprep$prepare(plig)
lig_pdbqt <- mprep$write_pdbqt_string(mm)

mprep$write_pdbqt_file("deneme.pdbqt", mm)

system2("qvina2")
