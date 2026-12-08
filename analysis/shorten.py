"""Short display names for the 95 exported hydrolases.
Rules compress RefSeq product wording only ("S8 family serine peptidase" ->
"S8 peptidase"); nothing is renamed and no function is added. SPECIAL holds the
cases the rules cannot shorten enough, each still a faithful contraction of the
RefSeq product. KNOWN holds the literature names of the experimentally
characterized enzymes, which are used instead of the RefSeq product."""
import re

SPECIAL = {
 "extracellular medium-chain-length polyhydroxyalkanoate depolymerase": "PHA depolymerase",
 "D-alanyl-D-alanine carboxypeptidase": "DD-carboxypeptidase",
 "penicillin-insensitive murein endopeptidase": "murein endopeptidase",
 "N-acetylmuramoyl-L-alanine amidase family protein": "MurNAc-L-Ala amidase",
 "LysM peptidoglycan-binding domain-containing protein": "LysM PG-binding",
 "transglycosylase SLT domain-containing protein": "SLT transglycosylase",
 "alpha-1,6-glucosidase domain-containing protein": "α-1,6-glucosidase",
 "polyribonucleotide nucleotidyltransferase": "PNPase",
 "DNA polymerase III subunit alpha": "DNA pol III α",
 "M20/M25/M40 family metallo-hydrolase": "M20/M25/M40 hydrolase",
 "carboxylesterase/lipase family protein": "carboxylesterase/lipase",
 "M14 family zinc carboxypeptidase": "M14 carboxypeptidase",
 "trypsin-like peptidase domain-containing protein": "trypsin-like peptidase",
 "trypsin-like serine peptidase": "trypsin-like peptidase",
 "trypsin-like serine protease": "trypsin-like peptidase",
 "murein hydrolase activator EnvC family protein": "murein hydr. activator",
 "ATP-dependent Clp protease proteolytic subunit": "protease subunit",
 "ATP-dependent zinc metalloprotease FtsH": "Zn metalloprotease",
 "signal peptide peptidase SppA": "signal peptide pept.",
 "D-alanyl-D-alanine carboxypeptidase/D-alanyl-D-alanine endopeptidase": "DD-carboxy/endopept.",
 "matrixin family metalloprotease": "matrixin metalloprot.",
 "zinc-dependent metalloprotease": "Zn metalloprotease",
 "transglycosylase domain-containing protein": "transglycosylase",
}

# literature names of the experimentally characterized enzymes (verified, see
# literature_verified.md); shown in bold on the figure
KNOWN = {
 "Bd0816": "DD-endopeptidase", "Bd0886": "L,D-transpeptidase", "Bd0519": "MltA-like",
 "Bd0599": "MltA-like", "Bd1244": "nuclease", "Bd0934": "nuclease", "Bd3507": "nuclease",
 "Bd2269": "exit protease", "Bd2692": "BspE", "Bd3709": "PhaZ", "Bd1075": "LD-carboxypeptidase",
}

def short(product):
    p = product
    if p in SPECIAL:
        return SPECIAL[p]
    p = re.sub(r" family protein$", "", p)
    p = re.sub(r" domain-containing protein$", " domain", p)
    p = p.replace(" family ", " ")
    p = p.replace("alpha/beta", "α/β").replace("alpha-", "α-").replace("gamma-", "γ-")
    p = p.replace("hypothetical protein", "hypothetical")
    p = re.sub(r"^3D domain$", "3D domain protein", p)
    return p
