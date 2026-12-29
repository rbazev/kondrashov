import time
from datetime import datetime
from pathlib import Path
import pandas as pd
import xmltodict as x2d
#from tqdm import tqdm
import os
from Bio import AlignIO, Entrez, SeqIO
from Bio.Seq import Seq

# How to get a key is described here: https://ncbiinsights.ncbi.nlm.nih.gov/2017/11/02/new-api-keys-for-the-e-utilities/
#Entrez.email = "razevedo@uh.edu"
#Entrez.api_key = "41b789f82f616365ce6551f9105906c1cb08"

Entrez.email = "miadesin@cougarnet.uh.edu"
Entrez.api_key = "01e178abf8f07c7ef7356a578b3d28f2c109"



########################
### GLOBAL VARIABLES ###
########################


# nucleotides in DNA
nucl = ("a", "c", "g", "t")


# 3-letter to 1-letter amino acid codes
one_letter = {
    "Ala": "A",
    "Arg": "R",
    "Asn": "N",
    "Asp": "D",
    "Cys": "C",
    "Glu": "E",
    "Gln": "Q",
    "Gly": "G",
    "His": "H",
    "Ile": "I",
    "Leu": "L",
    "Lys": "K",
    "Met": "M",
    "Phe": "F",
    "Pro": "P",
    "Ser": "S",
    "Thr": "T",
    "Trp": "W",
    "Tyr": "Y",
    "Val": "V",
    "Ter": "*",
    "=": "=",
    "Xaa": "X",
    "Sec": "Sec"
}


# genes in Kondrashov study
loci = [
    "ABCD1",
    "ALPL",
    "AR",
    "ATP7B",
    "BTK",
    "CASR",
    "CBS",
    "CFTR",
    "CYBB",
    "F7",
    "F8",
    "F9",
    "G6PD",
    "GALT",
    "GBA1",
    "GJB1",
    "HBB",
    "HPRT1",
    "IL2RG",
    "KCNH2",
    "KCNQ1",
    "L1CAM",
    "LDLR",
    "MPZ",
    "MYH7",
    "TYR",
    "PAH",
    "PMM2",
    "RHO",
    "TP53",
    "TTR",
    "VWF",
]


lociii = ['ABCA12',
 'ABCD1',
 'ACAD9',
 'ACADM',
 'ACADVL',
 'ACAT1',
 'ADA',
 'AGL',
 'AGXT',
 'AHI1',
 'AIRE',
 'ALMS1',
 'ALOX12B',
 'ALPL',
 'ANK1',
 'ANO5',
 'APC',
 'AR',
 'ARSA',
 'ARSB',
 'ASL',
 'ASPA',
 'ASPM',
 'ATM',
 'ATP7B',
 'BBS2',
 'BCKDHA',
 'BEST1',
 'BLM',
 'BRIP1',
 'BTD',
 'BTK',
 'CASR',
 'CBS',
 'CC2D2A',
 'CDH23',
 'CEP290',
 'CERKL',
 'CFTR',
 'CHD7',
 'CHEK2',
 'CLN3',
 'CNGB3',
 'CPS1',
 'CRB1',
 'CTNS',
 'CYBB',
 'CYP11B1',
 'CYP17A1',
 'CYP27A1',
 'DCLRE1C',
 'DICER1',
 'DUOX2',
 'EHMT1',
 'ELP1',
 'ERCC6',
 'EVC',
 'EVC2',
 'EXT1',
 'EXT2',
 'EYS',
 'F7',
 'F8',
 'F9',
 'FANCA',
 'FANCI',
 'FBN2',
 'FKRP',
 'FLCN',
 'FRAS1',
 'G6PD',
 'GAA',
 'GALC',
 'GALNS',
 'GALT',
 'GBA1',
 'GBE1',
 'GCDH',
 'GJB1',
 'GLB1',
 'GNE',
 'GNPTAB',
 'HBB',
 'HEXA',
 'HEXB',
 'HGD',
 'HGSNAT',
 'HMBS',
 'HPRT1',
 'HPS3',
 'IL2RG',
 'ITGA2B',
 'IVD',
 'KCNH2',
 'KCNQ1',
 'KRIT1',
 'L1CAM',
 'LDLR',
 'LIPA',
 'LOXHD1',
 'LPL',
 'LRPPRC',
 'LYST',
 'MAN2B1',
 'MCCC1',
 'MCCC2',
 'MED13L',
 'MFN2',
 'MKS1',
 'MMUT',
 'MPZ',
 'MSH2',
 'MTHFR',
 'MUTYH',
 'MYH7',
 'NAGLU',
 'NF1',
 'NF2',
 'NIPBL',
 'NPC1',
 'NSD1',
 'OCA2',
 'OPA1',
 'PAH',
 'PALB2',
 'PAX3',
 'PAX6',
 'PCDH15',
 'PCNT',
 'PKHD1',
 'PMM2',
 'POMGNT1',
 'PRPF31',
 'PYGM',
 'RAD50',
 'RARS2',
 'RECQL4',
 'RHO',
 'RP1',
 'RPGRIP1L',
 'SACS',
 'SATB2',
 'SCN4A',
 'SERPING1',
 'SGSH',
 'SI',
 'SLC12A6',
 'SLC25A13',
 'SLC26A4',
 'SMPD1',
 'SPAST',
 'SPG11',
 'SYNE1',
 'TCIRG1',
 'TMC1',
 'TMEM67',
 'TP53',
 'TPP1',
 'TSC1',
 'TTR',
 'TYR',
 'UNC13D',
 'USH1C',
 'USH2A',
 'VHL',
 'VPS13A',
 'VPS13B',
 'VWF',
 'WFS1',
 'WRN',
 'WT1',
 'XPC',
 'ZEB2',
 'ZFYVE26']




locie = [
    'AAAS', 'ABCA1', 'ABCA12', 'ABCA3', 'ABCA4', 'ABCB11', 'ABCB4', 'ABCC2',
    'ABCC6', 'ABCC8', 'ABCC9', 'ABCD1', 'ACAD9', 'ACADM', 'ACADS', 'ACADVL',
    'ACAN', 'ACAT1', 'ACO2', 'ACSF3', 'ACTA1', 'ACTB', 'ACTG1', 'ACVRL1',
    'ADA', 'ADA2', 'ADAMTS13', 'ADAMTS2', 'ADAMTSL4', 'ADAR', 'ADGRG1',
    'ADGRV1', 'ADNP', 'ADSL', 'AFG2A', 'AFG3L2', 'AGA', 'AGL', 'AGXT',
    'AHDC1', 'AHI1', 'AIPL1', 'AIRE', 'ALDH3A2', 'ALDH5A1', 'ALDH7A1',
    'ALDOB', 'ALG1', 'ALG6', 'ALMS1', 'ALOX12B', 'ALPK3', 'ALPL', 'ALS2',
    'AMT', 'ANK1', 'ANK2', 'ANKRD11', 'ANO5', 'ANOS1', 'APC', 'APOB', 'APRT',
    'AQP2', 'AR', 'ARG1', 'ARID1A', 'ARID1B', 'ARSA', 'ARSB', 'ARX', 'ASAH1',
    'ASH1L', 'ASL', 'ASNS', 'ASPA', 'ASPM', 'ASS1', 'ASXL1', 'ASXL3', 'ATL1',
    'ATM', 'ATP1A2', 'ATP1A3', 'ATP2A2', 'ATP6V0A4', 'ATP6V1B1', 'ATP7A',
    'ATP7B', 'ATP8B1', 'ATR', 'ATRX', 'AUTS2', 'AVPR2', 'AXIN2', 'BAG3',
    'BAP1', 'BARD1', 'BBS1', 'BBS10', 'BBS12', 'BBS2', 'BBS4', 'BBS7', 'BBS9',
    'BCKDHA', 'BCKDHB', 'BCS1L', 'BEST1', 'BLM', 'BMPR1A', 'BMPR2', 'BRAF',
    'BRAT1', 'BRCA1', 'BRCA2', 'BRIP1', 'BTD', 'BTK', 'C3', 'CACNA1A',
    'CACNA1C', 'CACNA1F', 'CACNA1S', 'CAD', 'CAMTA1', 'CAPN3', 'CASK', 'CASQ2',
    'CASR', 'CBS', 'CC2D2A', 'CCDC39', 'CCDC40', 'CCDC88C', 'CCM2', 'CD40LG',
    'CDC73', 'CDH1', 'CDH23', 'CDHR1', 'CDK13', 'CDKL5', 'CDKN2A', 'CEP152',
    'CEP164', 'CEP250', 'CEP290', 'CERKL', 'CFH', 'CFI', 'CFTR', 'CHAT',
    'CHD2', 'CHD3', 'CHD4', 'CHD7', 'CHD8', 'CHEK2', 'CHM', 'CHRNE', 'CLCN1',
    'CLCN4', 'CLCN5', 'CLCN7', 'CLCNKB', 'CLN3', 'CLN5', 'CLN6', 'CLN8',
    'CLRN1', 'CLTC', 'CNGA3', 'CNGB1', 'CNGB3', 'CNTNAP2', 'COL11A1',
    'COL11A2', 'COL12A1', 'COL17A1', 'COL18A1', 'COL1A1', 'COL1A2', 'COL27A1',
    'COL2A1', 'COL3A1', 'COL4A1', 'COL4A2', 'COL4A3', 'COL4A4', 'COL4A5',
    'COL5A1', 'COL5A2', 'COL6A1', 'COL6A2', 'COL6A3', 'COL7A1', 'COL9A1',
    'COLQ', 'COMP', 'COQ8A', 'CP', 'CPLANE1', 'CPS1', 'CPT1A', 'CPT2', 'CRB1',
    'CREBBP', 'CSF1R', 'CSNK2A1', 'CSNK2B', 'CSPP1', 'CTC1', 'CTCF', 'CTNNA1',
    'CTNNB1', 'CTNS', 'CTSC', 'CTSK', 'CUBN', 'CUL3', 'CUL7', 'CYBB',
    'CYP11B1', 'CYP11B2', 'CYP17A1', 'CYP19A1', 'CYP1B1', 'CYP21A2',
    'CYP27A1', 'CYP27B1', 'CYP4V2', 'DBT', 'DCLRE1C', 'DCX', 'DDC', 'DDX3X',
    'DDX41', 'DEAF1', 'DEPDC5', 'DES', 'DHCR7', 'DICER1', 'DLD', 'DLG4',
    'DMD', 'DNAH1', 'DNAH11', 'DNAH5', 'DNAH8', 'DNAH9', 'DNAI1', 'DNAI2',
    'DNM1', 'DNMT3A', 'DOCK6', 'DOCK8', 'DOK7', 'DPYD', 'DSG2', 'DSP', 'DST',
    'DUOX2', 'DYNC1H1', 'DYNC2H1', 'DYRK1A', 'DYSF', 'EBF3', 'EBP', 'ECHS1',
    'EDA', 'EDAR', 'EFTUD2', 'EHMT1', 'EIF2AK3', 'EIF2B5', 'ELAC2', 'ELANE',
    'ELN', 'ELP1', 'EMC1', 'ENG', 'ENPP1', 'EP300', 'EPG5', 'EPHB4', 'ERCC2',
    'ERCC6', 'ERCC8', 'ESCO2', 'ETFDH', 'ETHE1', 'EVC', 'EVC2', 'EXT1', 'EXT2',
    'EYA1', 'EYA4', 'EYS', 'F11', 'F5', 'F7', 'F8', 'F9', 'FAH', 'FAM161A',
    'FANCA', 'FANCC', 'FANCD2', 'FANCG', 'FANCI', 'FANCL', 'FANCM', 'FAS',
    'FBN1', 'FBN2', 'FBXL4', 'FBXO11', 'FECH', 'FGFR1', 'FGFR2', 'FGFR3',
    'FH', 'FHL1', 'FIG4', 'FKRP', 'FKTN', 'FLCN', 'FLG', 'FLNA', 'FLNB',
    'FLNC', 'FLT4', 'FMO3', 'FOXC1', 'FOXG1', 'FOXL2', 'FOXP1', 'FRAS1',
    'FREM2', 'FUCA1', 'G6PC1', 'G6PD', 'GAA', 'GABRA1', 'GABRB2', 'GABRB3',
    'GABRG2', 'GALC', 'GALK1', 'GALNS', 'GALT', 'GAMT', 'GATA2', 'GATAD2B',
    'GBA1', 'GBE1', 'GCDH', 'GCH1', 'GCK', 'GDAP1', 'GFAP', 'GFM1', 'GJA1',
    'GJB1', 'GJB2', 'GLA', 'GLB1', 'GLDC', 'GLE1', 'GLI3', 'GLRA1', 'GNAO1',
    'GNAS', 'GNB1', 'GNE', 'GNPTAB', 'GNPTG', 'GPR143', 'GRHPR', 'GRIN1',
    'GRIN2A', 'GRIN2B', 'GRN', 'GUCY2D', 'GUSB', 'HADHA', 'HADHB', 'HBA2',
    'HBB', 'HDAC8', 'HEXA', 'HEXB', 'HGD', 'HGSNAT', 'HLCS', 'HMBS', 'HMGCL',
    'HNF1A', 'HNF1B', 'HNF4A', 'HNRNPU', 'HOGA1', 'HPRT1', 'HPS1', 'HPS3',
    'HPS4', 'HPS5', 'HSD17B3', 'HSD17B4', 'HSD3B2', 'HSPG2', 'HUWE1', 'IDS',
    'IDUA', 'IFT122', 'IFT140', 'IFT172', 'IGF1R', 'IGHMBP2', 'IL12RB1',
    'IL2RG', 'IMPG2', 'INF2', 'INSR', 'INVS', 'IQCB1', 'IQSEC2', 'IRF6',
    'ITGA2B', 'ITGB2', 'ITGB3', 'ITGB4', 'ITPR1', 'IVD', 'JAG1', 'JAK3',
    'KAT6A', 'KAT6B', 'KCNA2', 'KCNB1', 'KCNH2', 'KCNJ1', 'KCNJ11', 'KCNJ2',
    'KCNQ1', 'KCNQ2', 'KCNT1', 'KCNV2', 'KDM5B', 'KDM5C', 'KDM6A', 'KDM6B',
    'KIAA0586', 'KIF11', 'KIF1A', 'KIF5A', 'KIF7', 'KIT', 'KMT2A', 'KMT2B',
    'KMT2C', 'KMT2D', 'KMT2E', 'KRAS', 'KRIT1', 'KRT14', 'KRT5', 'L1CAM',
    'LAMA1', 'LAMA2', 'LAMA3', 'LAMB2', 'LAMB3', 'LAMC2', 'LAMC3', 'LAMP2',
    'LCA5', 'LDLR', 'LIFR', 'LIPA', 'LMNA', 'LMX1B', 'LOXHD1', 'LPL', 'LRBA',
    'LRP2', 'LRP5', 'LRPPRC', 'LRSAM1', 'LYST', 'LZTR1', 'MAN2B1', 'MANBA',
    'MBD4', 'MBD5', 'MCCC1', 'MCCC2', 'MCOLN1', 'MCPH1', 'MECP2', 'MED12',
    'MED13L', 'MED17', 'MEF2C', 'MEN1', 'MERTK', 'MFN2', 'MFSD8', 'MITF',
    'MKKS', 'MKS1', 'MLC1', 'MLH1', 'MMAA', 'MMAB', 'MMACHC', 'MME', 'MMUT',
    'MPDZ', 'MPI', 'MPL', 'MPV17', 'MPZ', 'MRE11', 'MSH2', 'MSH3', 'MSH6',
    'MTHFR', 'MTM1', 'MTOR', 'MTR', 'MTRR', 'MTTP', 'MUTYH', 'MVK', 'MYBPC3',
    'MYH11', 'MYH2', 'MYH3', 'MYH7', 'MYO15A', 'MYO18B', 'MYO5B', 'MYO6',
    'MYO7A', 'MYT1L', 'NAA15', 'NAGLU', 'NAGS', 'NALCN', 'NBAS', 'NBEA',
    'NBN', 'NDP', 'NDUFAF5', 'NEB', 'NEK1', 'NEU1', 'NEXMIF', 'NF1', 'NF2',
    'NFIX', 'NFKB1', 'NGLY1', 'NIPBL', 'NKX2-1', 'NKX2-5', 'NLRP3', 'NMNAT1',
    'NOTCH1', 'NOTCH2', 'NOTCH3', 'NPC1', 'NPHP1', 'NPHP3', 'NPHP4', 'NPHS1',
    'NPHS2', 'NPR2', 'NPRL3', 'NR0B1', 'NR2E3', 'NR2F1', 'NR5A1', 'NSD1',
    'NTHL1', 'NTRK1', 'OAT', 'OCA2', 'OCRL', 'OFD1', 'OPA1', 'OPHN1', 'OTC',
    'OTOF', 'OTOG', 'OTOGL', 'P3H1', 'PAFAH1B1', 'PAH', 'PALB2', 'PANK2',
    'PARN', 'PAX2', 'PAX3', 'PAX6', 'PC', 'PCARE', 'PCCA', 'PCCB', 'PCDH15',
    'PCDH19', 'PCNT', 'PDE6A', 'PDE6B', 'PDE6C', 'PDHA1', 'PEPD', 'PEX1',
    'PEX10', 'PEX6', 'PEX7', 'PFKM', 'PHEX', 'PHGDH', 'PHIP', 'PHKA2', 'PHKB',
    'PIEZO1', 'PIEZO2', 'PIGN', 'PIK3CA', 'PKD1', 'PKD2', 'PKHD1', 'PKLR',
    'PKP2', 'PLA2G6', 'PLEC', 'PLOD1', 'PLP1', 'PMM2', 'PMP22', 'PMS2',
    'PNKP', 'PNPLA6', 'PNPT1', 'POGZ', 'POLE', 'POLG', 'POLR3A', 'POLR3B',
    'POMGNT1', 'POMT1', 'POMT2', 'POR', 'POT1', 'POU3F4', 'PPT1', 'PRF1',
    'PRKAR1A', 'PROC', 'PROM1', 'PROP1', 'PROS1', 'PRPF31', 'PRPF8', 'PRPH2',
    'PRRT2', 'PSAP', 'PSEN1', 'PTCH1', 'PTEN', 'PTPN11', 'PTS', 'PUF60',
    'PURA', 'PYGL', 'PYGM', 'RAD50', 'RAD51C', 'RAD51D', 'RAF1', 'RAG1',
    'RAG2', 'RAI1', 'RAPSN', 'RARS2', 'RASA1', 'RB1', 'RBM20', 'RDH12',
    'RECQL4', 'REEP1', 'RELN', 'RET', 'RHO', 'RP1', 'RP2', 'RPE65', 'RPGR',
    'RPGRIP1', 'RPGRIP1L', 'RPS19', 'RPS6KA3', 'RS1', 'RTEL1', 'RTTN',
    'RUNX1', 'RUNX2', 'RYR1', 'RYR2', 'SACS', 'SAMHD1', 'SATB2', 'SBF2',
    'SCN1A', 'SCN2A', 'SCN4A', 'SCN5A', 'SCN8A', 'SCN9A', 'SDCCAG8', 'SDHA',
    'SDHB', 'SDHC', 'SDHD', 'SEC23B', 'SELENON', 'SEPSECS', 'SERPINC1',
    'SERPING1', 'SETBP1', 'SETD5', 'SETX', 'SGCA', 'SGCB', 'SGCE', 'SGCG',
    'SGSH', 'SH3TC2', 'SHANK3', 'SHH', 'SHOX', 'SI', 'SIN3A', 'SKIC2', 'SKIC3',
    'SLC12A1', 'SLC12A3', 'SLC12A6', 'SLC16A2', 'SLC17A5', 'SLC20A2',
    'SLC22A5', 'SLC25A13', 'SLC26A2', 'SLC26A3', 'SLC26A4', 'SLC2A1',
    'SLC34A3', 'SLC37A4', 'SLC39A4', 'SLC3A1', 'SLC45A2', 'SLC4A1', 'SLC4A11',
    'SLC6A1', 'SLC6A8', 'SLC7A7', 'SLC7A9', 'SLX4', 'SMAD3', 'SMAD4',
    'SMARCA2', 'SMARCA4', 'SMARCAL1', 'SMARCB1', 'SMC1A', 'SMC3', 'SMCHD1',
    'SMPD1', 'SOD1', 'SOS1', 'SOX10', 'SOX11', 'SOX5', 'SOX9', 'SPAST',
    'SPG11', 'SPG7', 'SPINK5', 'SPRED1', 'SPTA1', 'SPTAN1', 'SPTB', 'SRD5A2',
    'STAR', 'STAT1', 'STAT3', 'STK11', 'STXBP1', 'STXBP2', 'SUFU', 'SUMF1',
    'SURF1', 'SYNE1', 'SYNGAP1', 'SZT2', 'TAFAZZIN', 'TAOK1', 'TBC1D24', 'TBCD',
    'TBCK', 'TBL1XR1', 'TBX5', 'TCF12', 'TCF20', 'TCF4', 'TCIRG1', 'TCOF1',
    'TECPR2', 'TECTA', 'TERT', 'TET2', 'TFR2', 'TG', 'TGFB2', 'TGFBR1',
    'TGFBR2', 'TGM1', 'TH', 'THRB', 'TJP2', 'TK2', 'TLK2', 'TMC1', 'TMEM67',
    'TMPRSS3', 'TNNI3', 'TNNT2', 'TNXB', 'TP53', 'TP63', 'TPM1', 'TPO',
    'TPP1', 'TRIM37', 'TRIO', 'TRIOBP', 'TRMU', 'TRPM1', 'TRPS1', 'TRPV4',
    'TSC1', 'TSC2', 'TSHR', 'TTC21B', 'TTC7A', 'TTLL5', 
    #'TTN', 
    'TTR',
    'TUBA1A', 'TUBB2B', 'TUBB3', 'TUBGCP6', 'TULP1', 'TWIST1', 'TWNK',
    'TYMP', 'TYR', 'TYRP1', 'UBE3A', 'UBR1', 'UMOD', 'UNC13D', 'UNC80',
    'USH1C', 'USH2A', 'USP9X', 'VCP', 'VHL', 'VPS13A', 'VPS13B', 'VPS13C',
    'VPS13D', 'VWF', 'WAS', 'WDFY3', 'WDR19', 'WDR45', 'WDR62', 'WFS1',
    'WNT10A', 'WRN', 'WT1', 'WWOX', 'XPC', 'ZBTB20', 'ZEB2', 'ZFYVE26',
    'ZNF469']

'''locieee= [
   ]'''



##########################
### RefSeq transcripts ###
##########################


def get_transcript_ids(gene):
    """
    Get RefSeq transcript sequence IDs from gene name.

    Collect all curated transcript variants (i.e., only NM_* accessions).

    Parameters
    ----------
    gene : str
        Gene name.

    Return
    ------
    list
        NCBI record IDs.
    """
    search_term = (
        "Homo sapiens[Organism] AND {0}[Gene Name] AND biomol_mrna[PROP] AND refseq[filter]".format(
            gene
        )
    )
    handle = Entrez.esearch(db="nucleotide", retmax=100, term=search_term, idtype="acc")
    search = Entrez.read(handle)
    search_ids = []
    for i in search["IdList"]:
        if i[:2] == "NM":
            search_ids.append(i)
    handle.close()
    return search_ids


def get_protein_ids(gene):
    """
    Get RefSeq protein sequence IDs from gene name.

    Parameters
    ----------
    gene : str
        Gene name.

    Return
    ------
    list
        NCBI record IDs.
    """
    search_term = "Homo sapiens[Organism] AND {0}[Gene Name] AND refseq[filter]".format(gene)
    handle = Entrez.esearch(db="protein", retmax=100, term=search_term, idtype="acc")
    search = Entrez.read(handle)
    search_ids = []
    for i in search["IdList"]:
        search_ids.append(i)
    handle.close()
    return search_ids


def get_transcript(transcript):
    """
    Get transcript record from ID.

    Parameters
    ----------
    transcript : str
        NCBI record ID.

    Return
    ------
    str
        Transcript record.
    """
    handle = Entrez.efetch(db="nucleotide", id=transcript, rettype="gb", retmode="xml")
    record = Entrez.read(handle)
    handle.close()
    return record[0]


def get_protein(protein):
    """
    Get protein record from ID.

    Parameters
    ----------
    protein : str
        NCBI record ID.

    Return
    ------
    str
        Protein record.
    """
    handle = Entrez.efetch(db="protein", id=protein, rettype="gb", retmode="xml")
    record = Entrez.read(handle)
    handle.close()
    return record[0]


def get_transcript_from_protein(protein):
    """
    Get transcript ID from protein record.

    Parameters
    ----------
    protein : str
        NCBI record ID.

    Returns
    -------
    str
        NCBI record ID.
    """
    rec = get_protein(protein)
    for feat in rec["GBSeq_feature-table"]:
        featkey = feat["GBFeature_key"]
        if featkey == "CDS":
            quals = feat["GBFeature_quals"]
            for qual in quals:
                qualkey = qual["GBQualifier_name"]
                if qualkey == "coded_by":
                    cds = qual["GBQualifier_value"]
                    return cds.split(":")[0]


def get_transcript_from_variant(variant):
    """
    Get transcript ID from ClinVar record.

    Parameters
    ----------
    variant : str
        Entry in 'Name' column for a gene obtained from ClinVar.

    Returns
    -------
    str
        NCBI record ID.
    """
    #transcriptgene = variant.split(":")[0]
    #transcript = transcriptgene.split("(")[0]
    transcript = variant.split("(")[0]
    return transcript


''' def get_change_from_variant(variant):
    """
    Interpret protein change from ClinVar record.

    Parameters
    ----------
    variant : str
        Entry in 'Name' column for a gene obtained from ClinVar.

    Returns
    -------
    tuple
        site : int
            Amino acid site (starting from 1).
        wild : str
            Wild type amino acid.
        mut : str
            Mutant amino acid.
    """
    
    if " (p." in variant:
        change = variant.split(" (p.")[1][:-1]
        wild = change[:3]
        mut = change[-3:]
        site = change[3:-3]
        return site, one_letter[wild], one_letter[mut]
    else:
        return None, None, None
'''



'''
def get_change_from_variant(variant):
    # function above modified 
    print(variant)

    if " (p." in variant:
        change = variant.split(" (p.")[1][:-1]
        print("change =", change)

        wild = change[:3]
        mut = change[-3:]
        site = change[3:-3]
        print(site, wild, mut)

        return site, one_letter[wild], one_letter[mut]
    else:
        return None, None, None
'''

def get_change_from_variant(variant):

    if " (p." not in variant:
        return None, None, None

    change = variant.split(" (p.")[1][:-1]

    wild = change[:3]

    # Handle synonymous variants (e.g., p.Gly387=)
    if change.endswith("="):
        site = change[3:-1]
        return site, one_letter[wild], one_letter[wild]

    # Handle all other protein-changing variants
    mut = change[-3:]
    site = change[3:-3]

    return site, one_letter[wild], one_letter[mut]


def get_all_changes(gene, transcript, pathogenic_only):
    """
    Retrieve all changes for a given gene linked to a particular transcript.

    Parameters
    ----------
    gene : str
        Gene name.
    transcript : str
        Transcript NCBI ID.
    pathogenic_only : bool
        Whether to consider only pathogenic variants.

    Returns
    -------
    tuple
        sites : list
            Mutant sites.
        wilds : list
            Wild type amino acids.
        muts : list
            Mutant amino acids.
        errs : list
            Names of variants where no change was detected.
    """
    sites = []
    wilds = []
    muts = []
    errs = []
    #if pathogenic_only:
    #    vardata = pd.read_csv("pathogenic/" + gene + "_clinvar.csv")
    #else:
    #    vardata = pd.read_table("clinvar/" + gene + "_clinvar.txt.txt", sep="\t")()
    if pathogenic_only:
        vardata = pd.read_csv("pathogenic_lociii/" + gene + ".csv", sep= "\t")
    else:
        vardata = pd.read_csv(gene + ".csv")
    n = len(vardata)
    for i in range(n):
        name = vardata["Name"][i]
        tmp_transcript = get_transcript_from_variant(name)
        if tmp_transcript == transcript:
            try:
                site, wild, mut = get_change_from_variant(name)
                sites.append(site)
                wilds.append(wild)
                muts.append(mut)
            #except:
            except Exception:
                print(name)
                raise
                #accession = vardata["Accession"][i]
                #errs.append((name, accession))
    return sites, wilds, muts
    #return sites, wilds, muts, errs


def get_transcripts_from_variants(gene, pathogenic_only):
    """
    Get transcript ID from all ClinVar records for a gene.

    Parameters
    ----------
    gene : str
        Gene name.
    pathogenic_only : bool
        Whether to consider only pathogenic variants.[clean_up.ipynb](clean_up.ipynb)

    Returns
    -------
    list
        NCBI record IDs.
    """
    # Clinvar files of interest are in 'pathogenic' folder
    if pathogenic_only:
        vardata = pd.read_csv("pathogenic_lociii/" + gene + ".csv", sep= "\t")
    else:
        vardata = pd.read_table("clinvar/" + gene + ".txt.txt", sep="\t")
    vartranscripts = []
    names = vardata["Name"].tolist()
    for name in names:
        transcript = get_transcript_from_variant(name)
        vartranscripts.append(transcript)
    return list(set(vartranscripts))

'''
def get_aln_positions(gene, protein):
    """
    Get list of sites in alignment corresponding to sites in human sequence.

    The site j in position i in the output means that site i in the human protein is in position j in the alignment.

    Parameters
    ----------
    gene : str
        Gene name.
    protein : str
        Protein NCBI ID.

    Returns
    -------
    list
        Sites (starting at 0).
    """
    for record in SeqIO.parse("fasta/{0}.fasta".format(gene), "fasta"):
        recordid = record.description.split(" ")[0]
        if recordid == protein:
            fasta = record
            break
    align = AlignIO.read("aln/{0}.aln".format(gene), "fasta")
    for record in align:
        if record.id == protein:
            aln = record
            break
    i = 0
    j = 0
    L = len(fasta)
    alni = []
    while i < L:
        if aln.seq[j] != "-":
            alni.append(j)
            i += 1
            j += 1
        else:
            j += 1
    return alni
'''



def get_aln_positions(gene, protein):
    """
    Get list of sites in alignment corresponding to sites in human sequence.

    The site j in position i in the output means that site i in the human protein is in position j in the alignment.

    Parameters
    ----------
    gene : str
        Gene name.
    protein : str
        Protein NCBI ID.

    Returns
    -------
    list
        Sites (starting at 0).
    """
    for filename in os.listdir("fasta_lociii_match"):
        if not filename.startswith(gene + "_"):
            continue
        filepath = os.path.join("fasta_lociii_match", filename)
        for record in SeqIO.parse(filepath, "fasta"):
            recordid = record.description.split(" ")[0]
            if recordid == protein:
                fasta = record
                break

    for filename in os.listdir("aln_lociii_match"):
        if not filename.startswith(gene + "_"):
            continue
        filepath = os.path.join("aln_lociii_match", filename)
        align = AlignIO.read(filepath, "fasta")
        for record in align:
            if record.id == protein:
                aln = record
                break
    i = 0
    j = 0
    L = len(fasta)
    alni = []
    while i < L:
        if aln.seq[j] != "-":
            alni.append(j)
            i += 1
            j += 1
        else:
            j += 1
    return alni




def remove_element(x, element):
    """
    Remove element from list.  If element is not in list do nothing.

    Parameters
    ----------
    x : list
        List.
    element : any
        List element to remove.
    """
    try:
        i = x.index(element)
        del x[i]
    except ValueError:
        pass


'''
def get_variable_sites(gene, protein, verbose):
    import os
    """
    Identify sites that are variable among the sequences in the alignment.

    Exclude gaps.

    Parameters
    ----------
    gene : str
        Gene name.
    protein : str
        Protein NCBI ID.

    Returns
    -------
    dict
        Other alleles present at each site.
    """
    variable = {}
    if verbose:
        print("Orig\tAln\tHuman\tOthers")

    for record in SeqIO.parse("fasta/{0}.fasta".format(gene), "fasta"):
        recordid = record.description.split(" ")[0]
        if recordid == protein:
            fasta = record
            break

    align = AlignIO.read("aln/{0}.aln".format(gene), "fasta")
    for record in align:
        if record.id == protein:
            aln = record
            break

    alni = get_aln_positions(gene, protein)
    L = len(fasta)
    for i in range(L):
        j = alni[i]
        counts = pd.Series(list(align[:, j])).value_counts()
        alleles = counts.index.tolist()
        remove_element(alleles, "-")
        n = len(alleles)
        remove_element(alleles, fasta[i])
        if n > 1:
            variable.update({i + 1: alleles})
            if verbose:
                print(gene, protein, j + 1, fasta[i], alleles, sep="\t")
    return variable
'''


# modified to fit naming stlye in fasta_match/ and aln_match/ directories
# this does not work for genes with more than one reference protein, I keep getting this 'index out of range error'
def get_variable_sites(gene, protein, verbose):
    """
    Identify sites that are variable among the sequences in the alignment.

    Exclude gaps.

    Parameters
    ----------
    gene : str
        Gene name.
    protein : str
        Protein NCBI ID.

    Returns
    -------
    dict
        Other alleles present at each site.
    """
    variable = {}
    if verbose:
        print("gene\tprotein\tOrig\tAln\tHuman\tOthers")

    fasta_file = os.path.join("fasta_lociii_match", f"{gene}_{protein}_match.fasta")
    #fasta = None
    for record in SeqIO.parse(fasta_file, "fasta"):
        recordid = record.description.split()[0]
        if recordid == protein:
            fasta = record
            break
    if fasta is None:
        raise ValueError(f"{protein} not found in {fasta_file}")  


    aln_file = os.path.join("aln_lociii_match", f"{gene}_{protein}_match.aln")    
    #fasta = None
    align = AlignIO.read(aln_file, "fasta")
    for record in align:
        if record.id == protein:
            aln = record
            break
    if aln is None:
        raise ValueError(f"{protein} not found in {aln_file}")

        
    alni = get_aln_positions(gene, protein)
    L = len(fasta)
    for i in range(L):
        j = alni[i]
        counts = pd.Series(list(align[:, j])).value_counts()
        alleles = counts.index.tolist()
        remove_element(alleles, "-")
        n = len(alleles)
        remove_element(alleles, fasta[i])
        if n > 1:
            variable.update({i + 1: alleles})
            if verbose:
                print(gene, protein, i + 1, j + 1, fasta[i], alleles, sep="\t")
    return variable




def get_transcript_variant_number(transcript_record):
    """
    Get transcript variant number from sequence definition.

    Return 0 if there is no indication.

    Parameters
    ----------
    transcript_record : dict
        Transcript record.

    Return
    ------
    int
        Transcript variant number.
    """
    gene_def = transcript_record["GBSeq_definition"]
    gene_def_list1 = gene_def.split("transcript variant ")
    if len(gene_def_list1) == 1:
        return 0
    else:
        gene_def_list2 = gene_def_list1[1].split(", ")
        return int(gene_def_list2[0])


def get_gene_abbrev(transcript_record):
    """
    Get abbreviated gene name from sequence definition.

    Parameters
    ----------
    transcript_record : dict
        Transcript record.

    Return
    ------
    str
        Abbreviated gene name.
    """
    gene_def = transcript_record["GBSeq_definition"]
    abbrev1 = gene_def.split("(")
    abbrev2 = abbrev1[1].split(")")
    return abbrev2[0]


def get_CDS(transcript_record):
    """
    Get the transcript, CDS, and protein sequences from a transcript record.

    Parameters
    ----------
    transcript_record : dict
        Transcript record.

    Return
    ------
    tuple (beg, end, seq, cds_seq, prot_seq)
        beg : int
            Beginning of CDS in transcript sequence (from 0).
        end : int
            End of CDS in transcript sequence (from 0).
        seq : Seq object
            Transcript sequence.
        cds_seq : Seq object
            Coding sequence.
        prot_seq : Seq object
            Protein sequence.
    """
    seq = transcript_record["GBSeq_sequence"]
    nfeatures = len(transcript_record["GBSeq_feature-table"])
    for i in range(nfeatures):
        f = transcript_record["GBSeq_feature-table"][i]
        if f["GBFeature_key"] == "CDS":
            loc = f["GBFeature_location"].split("..")
            beg = int(loc[0]) - 1
            end = int(loc[1])
            nquals = len(f["GBFeature_quals"])
            for j in range(nquals):
                q = f["GBFeature_quals"][j]
                if q["GBQualifier_name"] == "translation":
                    prot_seq = Seq(q["GBQualifier_value"])
                    cds_seq = Seq(seq[beg:end])
                    return beg, end, seq, cds_seq, prot_seq






def get_protein_from_transcript(transcript_record):
    """
    Extract the CDS and translated protein from an NCBI transcript record.

    Parameters
    ----------
    transcript_record : dict
        GenBank record returned by NCBI.

    Returns
    -------
    cds_seq : Bio.Seq.Seq
        Coding DNA sequence.
    prot_seq : Bio.Seq.Seq
        Protein sequence.
    protein_id : str
        RefSeq protein accession (e.g. NP_000024.2).
    start : int
        CDS start (0-based).
    end : int
        CDS end (Python slice end).
    """

    seq = transcript_record["GBSeq_sequence"]

    for feature in transcript_record["GBSeq_feature-table"]:

        if feature["GBFeature_key"] != "CDS":
            continue

        # Parse CDS coordinates
        start, end = feature["GBFeature_location"].split("..")
        start = int(start) - 1
        end = int(end)

        cds_seq = Seq(seq[start:end])

        protein_id = None
        prot_seq = None

        for qual in feature["GBFeature_quals"]:

            if qual["GBQualifier_name"] == "protein_id":
                protein_id = qual["GBQualifier_value"]

            elif qual["GBQualifier_name"] == "translation":
                prot_seq = Seq(qual["GBQualifier_value"])

        return cds_seq, prot_seq, protein_id, start, end

    raise ValueError("No CDS feature found.")




def mutate(seq, i, new):
    """
    Mutate DNA sequence at a particular site to a particular nucleotide.

    Parameters
    ----------
    seq : str or Seq object.
        DNA sequence.
    i : int
        Site number (from 0).
    new : str
        Mutant nucleotide.

    Returns
    -------
    str
        Mutant sequence.
    """
    L = len(seq)
    assert i < L
    assert seq[i] != new
    return seq[:i] + new + seq[(i + 1) :]


def get_all_site_mutants(seq, i):
    """
    Mutate DNA sequence at a particular site to all alternative nucleotides.

    Parameters
    ----------
    seq : str or Seq object.
        DNA sequence.
    i : int
        Site number (from 0).

    Returns
    -------
    list
        Mutant sequences.
    """
    mutants = []
    for j in nucl:
        if seq[i] != j:
            mutants.append(mutate(seq, i, j))
    return mutants


def get_all_mutants(seq):
    """
    Mutate DNA sequence at each site to all alternative nucleotides.

    Parameters
    ----------
    seq : str or Seq object.
        DNA sequence.

    Returns
    -------
    list
        Mutant sequences.
    """
    L = len(seq)
    mutants = []
    for i in range(L):
        mutants.extend(get_all_site_mutants(seq, i))
    return mutants


def get_codon_mutations(codon, verbose=False):
    """
    Generate all single mutants of a codon and evaluate their phenotypic effects.

    Parameters
    ----------
    codon : Seq object
        Codon DNA sequence.
    verbose : bool
        Whether to show breakdown of individual sequences.

    Returns
    -------
    tuple of ints
        Counts of synonymous, nonsynonymous, and nonsense mutations.
    """
    assert len(codon) == 3
    aa = codon.translate()
    if verbose:
        print("Reference:  ", codon, aa)
    syn = 0
    nonsyn = 0
    nonsen = 0
    mut_codons = get_all_mutants(codon)
    for mut_codon in mut_codons:
        mut_aa = mut_codon.translate()
        if mut_aa == aa:
            syn += 1
        else:
            if mut_aa == "*":
                nonsen += 1
            else:
                nonsyn += 1
        if verbose:
            print("   Mutant:  ", mut_codon, mut_aa, syn, nonsyn, nonsen)
    return syn, nonsyn, nonsen


def get_mutation_counts(seq, verbose=False):
    """
    Generate all single mutants of a sequence and evaluate their phenotypic effects.

    Parameters
    ----------
    seq : Seq object
        DNA sequence.
    verbose : bool
        Whether to show breakdown of individual codons.

    Returns
    -------
    tuple of ints
        Counts of synonymous, nonsynonymous, and nonsense mutations.
    """
    syn = 0
    nonsyn = 0
    nonsen = 0
    L = len(seq.translate(cds=True))
    for i in range(L):
        codon = seq[(i * 3) : ((i + 1) * 3)]
        newsyn, newnonsyn, newnonsen = get_codon_mutations(codon, verbose)
        syn += newsyn
        nonsyn += newnonsyn
        nonsen += newnonsen
    return syn, nonsyn, nonsen


########################
### ClinVar variants ###
########################


def get_variant_ids(gene):
    """
    Get variant IDs from gene name.

    Parameters
    ----------
    gene : str
        Gene name.

    Return
    ------
    list
        ClinVar IDs.

    """
    search_term = "{0}[Gene Name]".format(gene)
    handle = Entrez.esearch(db="clinvar", term=search_term, retmax=10000)
    search = Entrez.read(handle)
    search_ids = search["IdList"]
    handle.close()
    return len(search_ids), search_ids



def get_variant(variant):
    """
    Get ClinVar record from ID.

    Parameters
    ----------
    variant : str
        ClinVar record ID.

    Return
    ------
    dict
        ClinVar record.
    """
    handle = Entrez.efetch(
        db="clinvar", id=variant, rettype="vcv", is_varationid=True, from_esearch=True
    )
    tmp = x2d.parse(handle.read().decode("utf-8"))
    record = tmp["ClinVarResult-Set"]["VariationArchive"]
    handle.close()
    return record


def get_variant_details(variant_record):
    """
    Extract information from the @VariationName field.

    Parameters
    ----------
    variant_record : dict
        ClinVar record.

    Return
    ------
    tuple (gene_name, transcript, nucl, prot, mol_conseq)
        gene_name : str
            Abbreviated gene name.
        transcript : str
            Transcript name.
        nucl : str
            Nucleotide change.
        prot : str
            Protein change.
        mol_conseq : str
            Molecular consequence.
        effect : str
            Phenotypic effect.
    """

    

# Expected naming format: variant name should include amino acid change e.g NM_000033.4(ABCD1):c.1256T>C (p.Val419Ala)    
# So I'll Include a caveat for variants with differing naming format e.g 'NC_000023.11:g.155022771G>A'
    
    var_name = variant_record["@VariationName"]
    if "(" not in var_name:
        gene_name = "none"
        transcript = "none"
        nucl = "none"
        prot = "none"
        mol_conseq = "other"
    else:
        var_name_split1 = var_name.split("(")
        var_name_split2 = var_name_split1[1].split(")")
        gene_name = var_name_split2[0]
        transcript = var_name_split1[0]
        nucl = var_name_split2[1][3:-1]

        if len(var_name_split1) == 3:
            prot = var_name_split1[2][2:-1]
            if prot[-1] == "=":
                mol_conseq = "synonymous"
            elif prot[-3:] == "Ter":
                mol_conseq = "nonsense"
            else:
                mol_conseq = "missense"
        else:
            prot = "none"
            mol_conseq = "other"

        '''
        if variant_record["@RecordType"] == "interpreted":
            rec_type = "InterpretedRecord"
        elif variant_record["@RecordType"] == "included":
            rec_type = "IncludedRecord"
        elif variant_record["@RecordType"] == "classified":
            rec_type = "ClassifiedRecord"
        effect = variant_record[rec_type]["Interpretations"]["Interpretation"]["Description"] 
        '''

    return gene_name, transcript, nucl, prot, mol_conseq 
    #return gene_name, transcript, nucl, prot, mol_conseq, effect


def get_species(record):
    """
    Retrieve species name from NCBI sequence record.

    Parameters
    ----------
    record : Bio.SeqRecord
        Sequence record.

    Returns
    -------
    str
        Species name.
    """
    description = record.description
    species = description.split(" [")[1][:-1]
    return species


'''def get_alleles(gene, protein, site, verbose=True):
    """
    Get list of alleles at a particular site in the alignment.

    Parameters
    ----------
    gene : str
        Gene name.
    protein : str
        NCBI record ID.
    site : int
        Amino acid site.
    verbose : type
        Description of parameter `verbose`.
    """
    for record in SeqIO.parse("fasta/{0}.fasta".format(gene), "fasta"):
        recordid = record.description.split(" ")[0]
        if recordid == protein:
            fasta = record
            break

    align = AlignIO.read("aln/{0}.aln".format(gene), "fasta")
    for record in align:
        if record.id == protein:
            aln = record
            break

    i = site - 1
    alni = get_aln_positions(gene, protein)
    j = alni[i]
    if verbose:
        print("     Gene:", gene)
        print("    Human:", i + 1, fasta.seq[i])
        print("Alignment:", j + 1, aln.seq[j])
    counts = pd.Series(list(align[:, j])).value_counts()
    if len(counts) == 1:
        return False, i + 1, fasta.seq[i], counts
    else:
        if verbose:
            print(counts)
            print()
            for record in align:
                print(record[j], record.id, get_species(record))
        return True, i + 1, fasta.seq[i], counts'''


def get_alleles(gene, protein, site, verbose=True):
    """
    Get list of alleles at a particular site in the alignment.

    Parameters
    ----------
    gene : str
        Gene name.
    protein : str
        NCBI record ID.
    site : int
        Amino acid site.
    verbose : type
        Description of parameter `verbose`.
    """
    fasta_file = os.path.join("fasta_lociii_match", f"{gene}_{protein}_match.fasta")
    aln_file = os.path.join("aln_lociii_match", f"{gene}_{protein}_match.aln")

    for record in SeqIO.parse(fasta_file, "fasta"):
        recordid = record.description.split(" ")[0]
        if recordid == protein:
            fasta = record
            break

    align = AlignIO.read(aln_file, "fasta")
    for record in align:
        if record.id == protein:
            aln = record
            break
        
    i = site - 1
    alni = get_aln_positions(gene, protein)
    j = alni[i]
    if verbose:
        print("     Gene:", gene)
        print("    Human:", i + 1, fasta.seq[i])
        print("Alignment:", j + 1, aln.seq[j])
    counts = pd.Series(list(align[:, j])).value_counts()
    if len(counts) == 1:
        return False, i + 1, fasta.seq[i], counts
    else:
        if verbose:
            print(counts)
            print()
            for record in align:
                print(record[j], record.id, get_species(record))
        return True, i + 1, fasta.seq[i], counts




def get_alleles_with_species(gene, protein, site):

    fasta_file = os.path.join("fasta_lociii_match", f"{gene}_{protein}_match.fasta")
    aln_file = os.path.join("aln_lociii_match", f"{gene}_{protein}_match.aln")

    for record in SeqIO.parse(fasta_file, "fasta"):
        recordid = record.description.split(" ")[0]
        if recordid == protein:
            fasta = record
            break

    align = AlignIO.read(aln_file, "fasta")
    for record in align:
        if record.id == protein:
            aln = record
            break

    # Convert protein position to alignment position
    i = site - 1
    alni = get_aln_positions(gene, protein)
    j = alni[i]
    # Human/reference amino acid
    human_aa = fasta.seq[i]

    variants = []

    for record in align:
        aa = record[j]

        # Ignore reference and gaps
        if aa != human_aa and aa not in ["-", "X", "?"]:

            variants.append({
                "amino_acid": aa,
                "protein": record.id,
                "species": get_species(record)
            })

        return variants


'''
def get_species_with_allele(gene, protein, site, allele):
    """
    Get species with a particular amino acid at a particular site in the
    alignment.

    Parameters
    ----------
    gene : str
        Gene name.
    protein : str
        NCBI record ID.
    site : int
        Amino acid site.
    allele : int
        Particular amino acid at site.

    Returns
    -------
    list
        (species, protein ID) : tup
    """
    for record in SeqIO.parse("fasta/{0}.fasta".format(gene), "fasta"):
        recordid = record.description.split(" ")[0]
        if recordid == protein:
            fasta = record
            break
    align = AlignIO.read("aln/{0}.aln".format(gene), "fasta")
    for record in align:
        if record.id == protein:
            aln = record
            break
    i = site - 1
    alni = get_aln_positions(gene, protein)
    j = alni[i]
    alleles = pd.Series(list(align[:, j]))
    ii = alleles[alleles == allele].index.tolist()
    spp = []
    for i in ii:
        spp.append((get_species(align[i]), align[i].id))
    return spp'''



def get_species_with_allele(gene, protein, site, allele):
    """
    Get species with a particular amino acid at a particular site in the
    alignment.

    Parameters
    ----------
    gene : str
        Gene name.
    protein : str
        NCBI record ID.
    site : int
        Amino acid site.
    allele : int
        Particular amino acid at site.

    Returns
    -------
    list
        (species, protein ID) : tup
    """
    fasta_file = os.path.join("fasta_lociii_match", f"{gene}_{protein}_match.fasta")
    for record in SeqIO.parse(fasta_file, "fasta"):
        recordid = record.description.split(" ")[0]
        if recordid == protein:
            fasta = record
            break

    aln_file = os.path.join("aln_lociii_match", f"{gene}_{protein}_match.aln")
    align = AlignIO.read(aln_file, "fasta")
    for record in align:
        if record.id == protein:
            aln = record
            break
    i = site - 1
    alni = get_aln_positions(gene, protein)
    j = alni[i]
    alleles = pd.Series(list(align[:, j]))
    ii = alleles[alleles == allele].index.tolist()
    spp = []
    for i in ii:
        spp.append((get_species(align[i]), align[i].id))
    return spp





'''def local_compare_to_human(gene, human, site, nonhuman):
    for record in SeqIO.parse("fasta/{0}.fasta".format(gene), "fasta"):
        recordid = record.description.split(" ")[0]
        if recordid == human:
            fasta = record
            break
    align = AlignIO.read("aln/{0}.aln".format(gene), "fasta")
    L = len(align[0].seq)
    for record in align:
        if record.id == human:
            aln = record
        elif record.id == nonhuman:
            nonaln = record
    i = site - 1
    alni = get_aln_positions(gene, human)
    j = alni[i]
    diff = 0
    out = 0
    gaps = 0
    for delta in range(-10, 11):
        if 0 <= j + delta < L:
            print(delta, aln.seq[j + delta], nonaln.seq[j + delta])
            if (delta != 0) and (aln.seq[j + delta] != nonaln.seq[j + delta]):
                diff += 1
                if (aln.seq[j + delta] == "-") or (nonaln.seq[j + delta] == "-"):
                    gaps += 1
        else:
            print(delta, "outside sequence")
            out += 1
    return diff, gaps, out'''



def local_compare_to_human(gene, human, site, nonhuman):
    fasta_file = os.path.join("fasta_lociii_match", f"{gene}_{human}_match.fasta")
    for record in SeqIO.parse(fasta_file, "fasta"):
        recordid = record.description.split(" ")[0]
        if recordid == human:
            fasta = record
            break

    aln_file = os.path.join("aln_lociii_match", f"{gene}_{human}_match.aln")
    align = AlignIO.read(aln_file, "fasta")
    L = len(align[0].seq)
    for record in align:
        if record.id == human:
            aln = record
        elif record.id == nonhuman:
            nonaln = record
    i = site - 1
    alni = get_aln_positions(gene, human)
    j = alni[i]
    diff = 0
    out = 0
    gaps = 0
    for delta in range(-10, 11):
        if 0 <= j + delta < L:
            #vvx = delta
            print(delta, aln.seq[j + delta], nonaln.seq[j + delta])
            if (delta != 0) and (aln.seq[j + delta] != nonaln.seq[j + delta]):
                diff += 1
                if (aln.seq[j + delta] == "-") or (nonaln.seq[j + delta] == "-"):
                    gaps += 1
        else:
            print(delta, "outside sequence")
            out += 1

    return diff, gaps, out



def classify_flanking_regions(gene, human, site, nonhuman):
    fasta_file = os.path.join("fasta_lociii_match", f"{gene}_{human}_match.fasta")
    for record in SeqIO.parse(fasta_file, "fasta"):
        recordid = record.description.split(" ")[0]
        if recordid == human:
            fasta = record
            break

    aln_file = os.path.join("aln_lociii_match", f"{gene}_{human}_match.aln")
    align = AlignIO.read(aln_file, "fasta")
    L = len(align[0].seq)
    for record in align:
        if record.id == human:
            aln = record
        elif record.id == nonhuman:
            nonaln = record
    i = site - 1
    alni = get_aln_positions(gene, human)
    j = alni[i]
    diff = 0
    out = 0
    gaps = 0
    position_results = {}

    for delta in range(-10, 11):
        if 0 <= j + delta < L:
            human_aa = aln.seq[j + delta]
            species_aa = nonaln.seq[j + delta]
            #print(delta, human_aa, species_aa)

            if delta == 0:
                status = "CPD"
            elif human_aa == "-" or species_aa == "-":
                status = "gap"
                gaps += 1
            elif human_aa == species_aa:
                status = "match"
            else:
                status = "different"
                diff += 1    


            # Store the comparison
            position_results[delta] = {
            "human": human_aa,
            "species": species_aa,
            "status": status
            }

            # Don't count the CPD itself
            if delta != 0:
                if human_aa == "-" or species_aa == "-":
                    gaps += 1
                elif human_aa != species_aa:
                    diff += 1
        else:
            #print(delta, "outside sequence")
            out += 1
            position_results[delta] = {
            "human": None,
            "species": None,
            "status": "outside"
            }
    return diff, gaps, out, position_results






def global_compare_to_human(gene, human, nonhuman, verbose):
    differences = {}
    for record in SeqIO.parse("fasta/{0}.fasta".format(gene), "fasta"):
        recordid = record.description.split(" ")[0]
        if recordid == human:
            fasta = record
            break
    align = AlignIO.read("aln/{0}.aln".format(gene), "fasta")
    L = len(align[0].seq)
    for record in align:
        if record.id == human:
            aln = record
        elif record.id == nonhuman:
            nonaln = record
    for i in range(L):
        if (aln.seq[i] != nonaln.seq[i]) and (aln.seq[i] != "-") and (nonaln.seq[i] != "-"):
            if verbose:
                print(i + 1, aln.seq[i], nonaln.seq[i])
            differences.update({i + 1: (aln.seq[i], nonaln.seq[i])})
    return differences




def identify_unique_transcripts(gene):
    """
    Identify all unique transcript accessions associated with the
    pathogenic ClinVar variants for a gene.

    Parameters
    ----------
    gene : str
        Gene symbol (e.g., 'ALPL', 'ABCD1').

    Returns
    -------
    set
        Set of unique transcript accessions.
    """

    gene_df = pd.read_csv(f"pathogenic_lociii/{gene}.csv", sep= '\t')
    varids = gene_df["VariationID"].astype(str).tolist()

    unique_acc = set()

    #for varid in tqdm(varids, desc=f"{gene}: variants", disable = True):
    for varid in varids:
        try:
            varrec = get_variant(varid)
            #name, acc, mut, pmut, muttype, status = get_variant_details(varrec)
            name, acc, mut, pmut, muttype = get_variant_details(varrec)

            if acc is not None:
                unique_acc.add(acc)

        except Exception as e:
            ext = e
            #print(f"Error processing VariantID {varid}: {e}")

    #print(f"{gene}: Found {len(unique_acc)} unique transcript(s): {unique_acc}")
    print(f"'{gene}': {unique_acc},")
    #return unique_acc



def get_reference_proteins(gene, transcript):
    """
    Retrieve the reference protein(s) corresponding to the unique
    transcript(s) used by ClinVar for a gene.
    ----------
    gene : str
        Gene symbol (e.g., 'ALPL', 'ABCD1')
    Returns
    -------
    list of dict
        Each dictionary contains:
            - transcript
            - protein_id
            - protein_seq
    """
    #transcripts = identify_unique_transcripts(gene)

    proteins = []

    #for transcript in tqdm(sorted(transcripts), desc=f"{gene}: transcripts"):
    #    print(transcript)
    transcript_record = get_transcript(transcript)
    cds_seq, prot_seq, protein_id, start, end= get_protein_from_transcript(transcript_record)

    proteins.append({
            "transcript": transcript,
            "protein_id": protein_id,
            "protein_seq": prot_seq,
            "cds_seq": cds_seq,
            "cds_start": start,
            "cds_end": end
        })
    return proteins


def get_reference_proteins_only(gene, transcript):
    """
    Retrieve the reference protein(s) corresponding to the unique
    transcript(s) used by ClinVar for a gene.
    ----------
    gene : str
        Gene symbol (e.g., 'ALPL', 'ABCD1')
    Returns
    -------
    list of dict
        Each dictionary contains:
            - transcript
            - protein_id
            - protein_seq
    """
    #transcripts = identify_unique_transcripts(gene)

    #proteins = []

    #for transcript in tqdm(sorted(transcripts), desc=f"{gene}: transcripts"):
    #    print(transcript)
    transcript_record = get_transcript(transcript)
    cds_seq, prot_seq, protein_id, start, end= get_protein_from_transcript(transcript_record)
    proteins= protein_id
    #proteins.append({transcript : protein_id,
    #    })
    return proteins


#def write_best_species_matches(gene, reference_seq, aligner, outfile):
def write_best_species_matches(gene, reference_seq, aligner):
    """
    For each species in fasta/{gene}.fasta, keep the sequence with the
    highest alignment score to the human reference sequence (provided) and write
    them to fasta/{gene}_match.fasta.

    Parameters
    ----------
    gene : str
        Gene name (e.g. "ALPL")
    aligner : Bio.Align.PairwiseAligner
        Configured Biopython PairwiseAligner.
    reference_seq: Bio.Seq.Seq
        Reference Human sequence(s), from clinvar variants: (hum_sequences[0])

    """
    infile = f"fasta_lociii/{gene}.fasta"
    #outfile = f"fasta/{gene}_match.fasta"

    records = list(SeqIO.parse(infile, "fasta"))

    max_score = aligner.score(reference_seq, reference_seq)

    best = {}

    for record in records:
        species = "[" + record.description.split("[")[-1]
        score = round(aligner.score(reference_seq, record.seq) / max_score, 4)
        record_id = record.id
        if species not in best or score > best[species]["score"]:
            best[species] = {
                "record": record,
                "record_id": record_id,
                "score": score
            }
        #print(f"{record.id}: {species}: {score:.4f}")
    
    best_records = [v["record"] for v in best.values()]
    prott= best["[Homo sapiens]"]["record_id"]
    outfile = f"fasta_lociii_match/{gene}_{prott}_match.fasta"
    
    SeqIO.write(best_records, outfile, "fasta")
    
    #return record_id, species, score
    #print(f"{len(best_records)} sequences written to {outfile}")
    return best




def write_species_matches(gene, reference_seq, aligner):
    """
    For each species in fasta/{gene}.fasta, keep the sequence with the
    highest alignment score to the human reference sequence (provided) and write
    them to fasta/{gene}_match.fasta.

    Parameters
    ----------
    gene : str
        Gene name (e.g. "ALPL")
    aligner : Bio.Align.PairwiseAligner
        Configured Biopython PairwiseAligner.
    reference_seq: Bio.Seq.Seq
        Reference Human sequence(s), from clinvar variants: (hum_sequences[0])

    """
    infile = f"fasta_lociii/{gene}.fasta"
    #outfile = f"fasta/{gene}_match.fasta"

    records = list(SeqIO.parse(infile, "fasta"))

    max_score = aligner.score(reference_seq, reference_seq)

    best = {}

    for record in records:
        species = "[" + record.description.split("[")[-1]
        score = round(aligner.score(reference_seq, record.seq) / max_score, 4)
        record_id = record.id
        best[species] = {
            "record": record,
            "score": score
            }
        #print(f"{record.id}: {species}: {score:.4f}")
    
    best_records = [v["record"] for v in best.values()]
    #SeqIO.write(best_records, outfile, "fasta")
    
    #return record_id, species, score

    #print(f"{len(best_records)} sequences written to {outfile}")
    return best