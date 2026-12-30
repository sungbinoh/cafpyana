from . import getsyst
import pandas as pd
import numpy as np

# Regen systematic variations
# use mulitisim where possible
regen_systematics = [
    # CCQE
    "GENIEReWeight_SBN_v1_multisigma_VecFFCCQEshape",
    'GENIEReWeight_SBN_v1_multisigma_RPA_CCQE',
    'GENIEReWeight_SBN_v1_multisigma_CoulombCCQE',

    'GENIEReWeight_SBN_v1_multisigma_ZExpA1CCQE',
    'GENIEReWeight_SBN_v1_multisigma_ZExpA2CCQE',
    'GENIEReWeight_SBN_v1_multisigma_ZExpA3CCQE',
    'GENIEReWeight_SBN_v1_multisigma_ZExpA4CCQE',
    'ZExpPCAWeighter_SBNnusyst_b1',
    'ZExpPCAWeighter_SBNnusyst_b2',
    'ZExpPCAWeighter_SBNnusyst_b3',
    'ZExpPCAWeighter_SBNnusyst_b4'

    # "GENIEReWeight_SBN_v1_multisim_ZExpAVariationResponse",

    # MEC
    # "GENIEReWeight_SBN_v1_multisigma_NormNCMEC",
    'GENIEReWeight_SBN_v1_multisigma_NormCCMEC',
    'GENIEReWeight_SBN_v1_multisigma_NormNCMEC',
    "GENIEReWeight_SBN_v1_multisigma_DecayAngMEC",

    # RES
    # "GENIEReWeight_SBN_v1_multisim_CCRESVariationResponse",
    # "GENIEReWeight_SBN_v1_multisim_NCRESVariationResponse",
    'GENIEReWeight_SBN_v1_multisim_RDecBR1gamma',
    'GENIEReWeight_SBN_v1_multisim_RDecBR1eta',
    "GENIEReWeight_SBN_v1_multisigma_Theta_Delta2Npi",
    "GENIEReWeight_SBN_v1_multisigma_ThetaDelta2NRad",

    "GENIEReWeight_SBN_v1_multisigma_MaCCRES",
    "GENIEReWeight_SBN_v1_multisigma_MaNCRES",
    "GENIEReWeight_SBN_v1_multisigma_MvCCRES",
    "GENIEReWeight_SBN_v1_multisigma_MvNCRES",

    # Non-Res
    'GENIEReWeight_SBN_v1_multisim_NonRESBGvpCC1pi',
    'GENIEReWeight_SBN_v1_multisim_NonRESBGvpCC2pi',
    'GENIEReWeight_SBN_v1_multisim_NonRESBGvpNC1pi',
    'GENIEReWeight_SBN_v1_multisim_NonRESBGvpNC2pi',
    'GENIEReWeight_SBN_v1_multisim_NonRESBGvnCC1pi',
    'GENIEReWeight_SBN_v1_multisim_NonRESBGvnCC2pi',
    'GENIEReWeight_SBN_v1_multisim_NonRESBGvnNC1pi',
    'GENIEReWeight_SBN_v1_multisim_NonRESBGvnNC2pi',
    'GENIEReWeight_SBN_v1_multisim_NonRESBGvbarpCC1pi',
    'GENIEReWeight_SBN_v1_multisim_NonRESBGvbarpCC2pi',
    'GENIEReWeight_SBN_v1_multisim_NonRESBGvbarpNC1pi',
    'GENIEReWeight_SBN_v1_multisim_NonRESBGvbarpNC2pi',
    'GENIEReWeight_SBN_v1_multisim_NonRESBGvbarnCC1pi',
    'GENIEReWeight_SBN_v1_multisim_NonRESBGvbarnCC2pi',
    'GENIEReWeight_SBN_v1_multisim_NonRESBGvbarnNC1pi',
    'GENIEReWeight_SBN_v1_multisim_NonRESBGvbarnNC2pi',

    # DIS
    # "GENIEReWeight_SBN_v1_multisim_DISBYVariationResponse",
    'GENIEReWeight_SBN_v1_multisigma_AhtBY',
    'GENIEReWeight_SBN_v1_multisigma_BhtBY',
    'GENIEReWeight_SBN_v1_multisigma_CV1uBY',
    'GENIEReWeight_SBN_v1_multisigma_CV2uBY',

    # COH
    "GENIEReWeight_SBN_v1_multisigma_NormCCCOH", # Handled by re-tuning
    "GENIEReWeight_SBN_v1_multisigma_NormNCCOH",

    # FSI
    # "GENIEReWeight_SBN_v1_multisim_FSI_pi_VariationResponse",
    # "GENIEReWeight_SBN_v1_multisim_FSI_N_VariationResponse",
    'GENIEReWeight_SBN_v1_multisigma_MFP_pi',
    'GENIEReWeight_SBN_v1_multisigma_FrCEx_pi',
    'GENIEReWeight_SBN_v1_multisigma_FrInel_pi',
    'GENIEReWeight_SBN_v1_multisigma_FrAbs_pi',
    'GENIEReWeight_SBN_v1_multisigma_FrPiProd_pi',
    'GENIEReWeight_SBN_v1_multisigma_MFP_N',
    'GENIEReWeight_SBN_v1_multisigma_FrCEx_N',
    'GENIEReWeight_SBN_v1_multisigma_FrInel_N',
    'GENIEReWeight_SBN_v1_multisigma_FrAbs_N',
    'GENIEReWeight_SBN_v1_multisigma_FrPiProd_N',

    # NCEL
    # "GENIEReWeight_SBN_v1_multisim_NCELVariationResponse",
    'GENIEReWeight_SBN_v1_multisigma_MaNCEL',
    'GENIEReWeight_SBN_v1_multisigma_EtaNCEL',
]

# AR23 knobs
ar23p_genie_systematics = [
    'ZExpPCAWeighter_SBNNuSyst_multisigma_D_ZExp_b1',
    'ZExpPCAWeighter_SBNNuSyst_multisigma_D_ZExp_b2',
    'ZExpPCAWeighter_SBNNuSyst_multisigma_D_ZExp_b3',
    'ZExpPCAWeighter_SBNNuSyst_multisigma_D_ZExp_b4',
    'ZExpPCAWeighter_SBNNuSyst_multisigma_MvA_ZExp_b1',
    'ZExpPCAWeighter_SBNNuSyst_multisigma_MvA_ZExp_b2',
    'ZExpPCAWeighter_SBNNuSyst_multisigma_MvA_ZExp_b3',
    'ZExpPCAWeighter_SBNNuSyst_multisigma_MvA_ZExp_b4',
    'CCQETemplateReweight_SBNNuSyst_multisigma_SF_q0bin1',
    'CCQETemplateReweight_SBNNuSyst_multisigma_SF_q0bin2',
    'CCQETemplateReweight_SBNNuSyst_multisigma_SF_q0bin3',
    'CCQETemplateReweight_SBNNuSyst_multisigma_SF_q0bin4',
    'CCQETemplateReweight_SBNNuSyst_multisigma_SF_q0bin5',
    'CCQETemplateReweight_SBNNuSyst_multisigma_HF_q0bin1',
    'CCQETemplateReweight_SBNNuSyst_multisigma_HF_q0bin2',
    'CCQETemplateReweight_SBNNuSyst_multisigma_HF_q0bin3',
    'CCQETemplateReweight_SBNNuSyst_multisigma_HF_q0bin4',
    'CCQETemplateReweight_SBNNuSyst_multisigma_HF_q0bin5',
    'CCQETemplateReweight_SBNNuSyst_multisigma_CRPA_q0bin1',
    'CCQETemplateReweight_SBNNuSyst_multisigma_CRPA_q0bin2',
    'CCQETemplateReweight_SBNNuSyst_multisigma_CRPA_q0bin3',
    'CCQETemplateReweight_SBNNuSyst_multisigma_CRPA_q0bin4',
    'CCQETemplateReweight_SBNNuSyst_multisigma_CRPA_q0bin5',
    'QEInterference_SBNNuSyst_multisigma_INT_QEIntf_dial_0',
    'QEInterference_SBNNuSyst_multisigma_INT_QEIntf_dial_1',
    'QEInterference_SBNNuSyst_multisigma_INT_QEIntf_dial_2',
    'QEInterference_SBNNuSyst_multisigma_INT_QEIntf_dial_3',
    'QEInterference_SBNNuSyst_multisigma_INT_QEIntf_dial_4',
    'QEInterference_SBNNuSyst_multisigma_INT_QEIntf_dial_5',
    'GENIEReWeight_SBNNuSyst_multisigma_EDepFSI_VecFFCCQEshape',
    'GENIEReWeight_SBNNuSyst_multisigma_EDepFSI_CoulombCCQE',
    'GENIEReWeight_SBNNuSyst_multisigma_EDepFSI_NormCCMEC',
    'GENIEReWeight_SBNNuSyst_multisigma_EDepFSI_NormNCMEC',
    'GENIEReWeight_SBNNuSyst_multisigma_EDepFSI_DecayAngMEC',
    'GENIEReWeight_SBNNuSyst_multisigma_EDepFSI_MFP_pi',
    'GENIEReWeight_SBNNuSyst_multisigma_EDepFSI_FrCEx_pi',
    'GENIEReWeight_SBNNuSyst_multisigma_EDepFSI_FrInel_pi',
    'GENIEReWeight_SBNNuSyst_multisigma_EDepFSI_FrAbs_pi',
    'GENIEReWeight_SBNNuSyst_multisigma_EDepFSI_FrPiProd_pi',
    'MECq0q3InterpWeighting_SuSAv2ToValenica_q0binned_MECResponse_q0bin0',
    'MECq0q3InterpWeighting_SuSAv2ToValenica_q0binned_MECResponse_q0bin1',
    'MECq0q3InterpWeighting_SuSAv2ToValenica_q0binned_MECResponse_q0bin2',
    'MECq0q3InterpWeighting_SuSAv2ToValenica_q0binned_MECResponse_q0bin3',
    'MECq0q3InterpWeighting_SuSAv2ToMartini_q0binned_MECResponse_q0bin0',
    'MECq0q3InterpWeighting_SuSAv2ToMartini_q0binned_MECResponse_q0bin1',
    'MECq0q3InterpWeighting_SuSAv2ToMartini_q0binned_MECResponse_q0bin2',
    'MECq0q3InterpWeighting_SuSAv2ToMartini_q0binned_MECResponse_q0bin3'
]

# AR25 knobs: ar23p_genie_systematics translated to the names in Gen2 (AR25 tune) flat.cafs,
# plus the other knobs of nusystematics fcl/Ar25+_knobs
ar25p_genie_systematics = [
    # CCQE, z-expansion
    'ZExpPCAWeighter_SBN_v3_Deut_b1',
    'ZExpPCAWeighter_SBN_v3_Deut_b2',
    'ZExpPCAWeighter_SBN_v3_Deut_b3',
    'ZExpPCAWeighter_SBN_v3_Deut_b4',
    'ZExpPCAWeighter_SBN_v3_MvA_b1',
    'ZExpPCAWeighter_SBN_v3_MvA_b2',
    'ZExpPCAWeighter_SBN_v3_MvA_b3',
    'ZExpPCAWeighter_SBN_v3_MvA_b4',

    # CCQE, nuclear model. q0bin0-4 here are q0bin1-5 in ar23p
    # SFToLFG is the inverse of SF in ar23p, SFToHF replaces HF (baseline is now SF)
    'CCQETemplateReweight_SBN_v3_SFToLFG_q0bin0',
    'CCQETemplateReweight_SBN_v3_SFToLFG_q0bin1',
    'CCQETemplateReweight_SBN_v3_SFToLFG_q0bin2',
    'CCQETemplateReweight_SBN_v3_SFToLFG_q0bin3',
    'CCQETemplateReweight_SBN_v3_SFToLFG_q0bin4',
    'CCQETemplateReweight_SBN_v3_SFToHF_q0bin0',
    'CCQETemplateReweight_SBN_v3_SFToHF_q0bin1',
    'CCQETemplateReweight_SBN_v3_SFToHF_q0bin2',
    'CCQETemplateReweight_SBN_v3_SFToHF_q0bin3',
    'CCQETemplateReweight_SBN_v3_SFToHF_q0bin4',
    'CCQETemplateReweight_SBN_v3_HFToCRPA_q0bin0',
    'CCQETemplateReweight_SBN_v3_HFToCRPA_q0bin1',
    'CCQETemplateReweight_SBN_v3_HFToCRPA_q0bin2',
    'CCQETemplateReweight_SBN_v3_HFToCRPA_q0bin3',
    'CCQETemplateReweight_SBN_v3_HFToCRPA_q0bin4',
    'QEInterference_SBN_v3_QEIntf_dial_0',
    'QEInterference_SBN_v3_QEIntf_dial_1',
    'QEInterference_SBN_v3_QEIntf_dial_2',
    'QEInterference_SBN_v3_QEIntf_dial_3',
    'QEInterference_SBN_v3_QEIntf_dial_4',
    'QEInterference_SBN_v3_QEIntf_dial_5',

    # EDepFSI knobs in ar23p, saved as SBN_v1 in Gen2
    'GENIEReWeight_SBN_v1_multisigma_VecFFCCQEshape',
    'GENIEReWeight_SBN_v1_multisigma_CoulombCCQE',
    'GENIEReWeight_SBN_v1_multisigma_NormCCMEC',
    'GENIEReWeight_SBN_v1_multisigma_NormNCMEC',
    'GENIEReWeight_SBN_v1_multisigma_DecayAngMEC',
    'GENIEReWeight_SBN_v1_multisigma_MFP_pi',
    'GENIEReWeight_SBN_v1_multisigma_FrCEx_pi',
    'GENIEReWeight_SBN_v1_multisigma_FrInel_pi',
    'GENIEReWeight_SBN_v1_multisigma_FrAbs_pi',
    'GENIEReWeight_SBN_v1_multisigma_FrPiProd_pi',

    # MEC
    'MECq0q3InterpWeighting_SBN_v3_SuSAToVal_MECResponse_q0bin0',
    'MECq0q3InterpWeighting_SBN_v3_SuSAToVal_MECResponse_q0bin1',
    'MECq0q3InterpWeighting_SBN_v3_SuSAToVal_MECResponse_q0bin2',
    'MECq0q3InterpWeighting_SBN_v3_SuSAToVal_MECResponse_q0bin3',
    'MECq0q3InterpWeighting_SBN_v3_SuSAToMar_MECResponse_q0bin0',
    'MECq0q3InterpWeighting_SBN_v3_SuSAToMar_MECResponse_q0bin1',
    'MECq0q3InterpWeighting_SBN_v3_SuSAToMar_MECResponse_q0bin2',
    'MECq0q3InterpWeighting_SBN_v3_SuSAToMar_MECResponse_q0bin3',

    # Not in ar23p: nucleon FSI and pion absorption
    'GENIEReWeight_SBN_v3_FrG4_N',
    'GENIEReWeight_SBN_v3_FrINCL_N',
    'GENIEReWeight_SBN_v3_FrG4LoE_N',
    'GENIEReWeight_SBN_v3_FrINCLLoE_N',
    'GENIEReWeight_SBN_v3_FrG4M1E_N',
    'GENIEReWeight_SBN_v3_FrINCLM1E_N',
    'GENIEReWeight_SBN_v3_FrG4M2E_N',
    'GENIEReWeight_SBN_v3_FrINCLM2E_N',
    'GENIEReWeight_SBN_v3_FrG4HiE_N',
    'GENIEReWeight_SBN_v3_FrINCLHiE_N',
    'GENIEReWeight_SBN_v3_MFPLoE_N',
    'GENIEReWeight_SBN_v3_MFPM1E_N',
    'GENIEReWeight_SBN_v3_MFPM2E_N',
    'GENIEReWeight_SBN_v3_MFPHiE_N',
    'GENIEReWeight_SBN_v3_FrKin_PiProFix_N',
    'GENIEReWeight_SBN_v3_FrKin_PiProBias_N',
    'PionAbsWeighter_SBN_v3_QuasiDeuteronFraction',

    # Not in ar23p, from the GUMP selection (gputnam/cafpyana, GUMP branch, gump/loaddf.py)
    # == RES
    'GENIEReWeight_SBN_v1_multisigma_Theta_Delta2Npi',
    'GENIEReWeight_SBN_v1_multisigma_ThetaDelta2NRad',
    'GENIEReWeight_SBN_v1_multisigma_MaCCRES',
    'GENIEReWeight_SBN_v1_multisigma_MaNCRES',
    'GENIEReWeight_SBN_v1_multisigma_MvCCRES',
    'GENIEReWeight_SBN_v1_multisigma_MvNCRES',
    'GENIEReWeight_SBN_v1_multisigma_RDecBR1gamma',
    'GENIEReWeight_SBN_v1_multisigma_RDecBR1eta',
    # == Non-RES
    'GENIEReWeight_SBN_v1_multisim_NonRESBGvpCC1pi',
    'GENIEReWeight_SBN_v1_multisim_NonRESBGvpCC2pi',
    'GENIEReWeight_SBN_v1_multisim_NonRESBGvpNC1pi',
    'GENIEReWeight_SBN_v1_multisim_NonRESBGvpNC2pi',
    'GENIEReWeight_SBN_v1_multisim_NonRESBGvnCC1pi',
    'GENIEReWeight_SBN_v1_multisim_NonRESBGvnCC2pi',
    'GENIEReWeight_SBN_v1_multisim_NonRESBGvnNC1pi',
    'GENIEReWeight_SBN_v1_multisim_NonRESBGvnNC2pi',
    'GENIEReWeight_SBN_v1_multisim_NonRESBGvbarpCC1pi',
    'GENIEReWeight_SBN_v1_multisim_NonRESBGvbarpCC2pi',
    'GENIEReWeight_SBN_v1_multisim_NonRESBGvbarpNC1pi',
    'GENIEReWeight_SBN_v1_multisim_NonRESBGvbarpNC2pi',
    'GENIEReWeight_SBN_v1_multisim_NonRESBGvbarnCC1pi',
    'GENIEReWeight_SBN_v1_multisim_NonRESBGvbarnCC2pi',
    'GENIEReWeight_SBN_v1_multisim_NonRESBGvbarnNC1pi',
    'GENIEReWeight_SBN_v1_multisim_NonRESBGvbarnNC2pi',
    # == DIS
    'GENIEReWeight_SBN_v1_multisigma_AhtBY',
    'GENIEReWeight_SBN_v1_multisigma_BhtBY',
    'GENIEReWeight_SBN_v1_multisigma_CV1uBY',
    'GENIEReWeight_SBN_v1_multisigma_CV2uBY',
    # == COH
    'GENIEReWeight_SBN_v1_multisigma_NormCCCOH',
    'GENIEReWeight_SBN_v1_multisigma_NormNCCOH',
    # == NCEL
    'GENIEReWeight_SBN_v1_multisigma_MaNCEL',
    'GENIEReWeight_SBN_v1_multisigma_EtaNCEL',

    # New in Ar25+: removal energy and RES (nusystematics PR 73, prototype)
    # Not in the Respin_10 flat.cafs. Uncomment once the files have them, and check the names
    #'ArgonSFWeighter_Ar25plus_SF_SF_PeakPos',
    #'ArgonSFWeighter_Ar25plus_SF_SF_Width',
    #'ArgonSFWeighter_Ar25plus_SF_SF_CorrStrength',
    #'ArgonSFWeighter_Ar25plus_SF_SF_CorrThreshold',
    #'ArgonSFWeighter_Ar25plus_SF_SF_DeepShellStrength',
    #'ArgonSFWeighter_Ar25plus_SF_SF_GENIEToJLab',
    #'RESTemplateReweight_Ar25plus_RES_SFToLFG_RES_SFToLFG',
]

# For reference: all GENIE knobs saved in the Gen2 Respin_10 (Ar25plus) flat.cafs
# == SBN_v1, sigma variations. Weights are saved in the order -1,+1,-2,+2,-3,+3 sigma unless noted
gen2_genie_sbn_v1_multisigma = [
    'GENIEReWeight_SBN_v1_multisigma_ZExpA1CCQE',
    'GENIEReWeight_SBN_v1_multisigma_ZExpA2CCQE',
    'GENIEReWeight_SBN_v1_multisigma_ZExpA3CCQE',
    'GENIEReWeight_SBN_v1_multisigma_ZExpA4CCQE',
    'GENIEReWeight_SBN_v1_multisigma_VecFFCCQEshape', # 1 weight (morph)
    'GENIEReWeight_SBN_v1_multisigma_RPA_CCQE',
    'GENIEReWeight_SBN_v1_multisigma_CoulombCCQE',
    'GENIEReWeight_SBN_v1_multisigma_NormCCMEC',
    'GENIEReWeight_SBN_v1_multisigma_NormNCMEC',
    'GENIEReWeight_SBN_v1_multisigma_DecayAngMEC', # 1 weight (morph)
    'GENIEReWeight_SBN_v1_multisigma_MaNCEL',
    'GENIEReWeight_SBN_v1_multisigma_EtaNCEL',
    'GENIEReWeight_SBN_v1_multisigma_MaCCRES',
    'GENIEReWeight_SBN_v1_multisigma_MvCCRES',
    'GENIEReWeight_SBN_v1_multisigma_MaNCRES',
    'GENIEReWeight_SBN_v1_multisigma_MvNCRES',
    'GENIEReWeight_SBN_v1_multisigma_NonRESBGvpCC1pi',
    'GENIEReWeight_SBN_v1_multisigma_NonRESBGvpCC2pi',
    'GENIEReWeight_SBN_v1_multisigma_NonRESBGvpNC1pi',
    'GENIEReWeight_SBN_v1_multisigma_NonRESBGvpNC2pi',
    'GENIEReWeight_SBN_v1_multisigma_NonRESBGvnCC1pi',
    'GENIEReWeight_SBN_v1_multisigma_NonRESBGvnCC2pi',
    'GENIEReWeight_SBN_v1_multisigma_NonRESBGvnNC1pi',
    'GENIEReWeight_SBN_v1_multisigma_NonRESBGvnNC2pi',
    'GENIEReWeight_SBN_v1_multisigma_NonRESBGvbarpCC1pi',
    'GENIEReWeight_SBN_v1_multisigma_NonRESBGvbarpCC2pi',
    'GENIEReWeight_SBN_v1_multisigma_NonRESBGvbarpNC1pi',
    'GENIEReWeight_SBN_v1_multisigma_NonRESBGvbarpNC2pi',
    'GENIEReWeight_SBN_v1_multisigma_NonRESBGvbarnCC1pi',
    'GENIEReWeight_SBN_v1_multisigma_NonRESBGvbarnCC2pi',
    'GENIEReWeight_SBN_v1_multisigma_NonRESBGvbarnNC1pi',
    'GENIEReWeight_SBN_v1_multisigma_NonRESBGvbarnNC2pi',
    'GENIEReWeight_SBN_v1_multisigma_RDecBR1gamma',
    'GENIEReWeight_SBN_v1_multisigma_RDecBR1eta',
    'GENIEReWeight_SBN_v1_multisigma_Theta_Delta2Npi', # 1 weight (morph)
    'GENIEReWeight_SBN_v1_multisigma_ThetaDelta2NRad', # 1 weight (morph)
    'GENIEReWeight_SBN_v1_multisigma_NormCCCOH',
    'GENIEReWeight_SBN_v1_multisigma_NormNCCOH',
    'GENIEReWeight_SBN_v1_multisigma_AhtBY',
    'GENIEReWeight_SBN_v1_multisigma_BhtBY',
    'GENIEReWeight_SBN_v1_multisigma_CV1uBY',
    'GENIEReWeight_SBN_v1_multisigma_CV2uBY',
    'GENIEReWeight_SBN_v1_multisigma_MFP_pi',
    'GENIEReWeight_SBN_v1_multisigma_FrCEx_pi',
    'GENIEReWeight_SBN_v1_multisigma_FrInel_pi',
    'GENIEReWeight_SBN_v1_multisigma_FrAbs_pi',
    'GENIEReWeight_SBN_v1_multisigma_FrPiProd_pi',
    'GENIEReWeight_SBN_v1_multisigma_MFP_N',
    'GENIEReWeight_SBN_v1_multisigma_FrCEx_N',
    'GENIEReWeight_SBN_v1_multisigma_FrInel_N',
    'GENIEReWeight_SBN_v1_multisigma_FrAbs_N',
    'GENIEReWeight_SBN_v1_multisigma_FrPiProd_N',
    'MINERvAE2p2h_SBN_v1_E2p2h_A_nu',
    'MINERvAE2p2h_SBN_v1_E2p2h_B_nu',
    'MINERvAE2p2h_SBN_v1_E2p2h_A_nubar',
    'MINERvAE2p2h_SBN_v1_E2p2h_B_nubar',
    'MINERvAq0q3Weighting_SBN_v1_Mnv2p2hGaussEnhancement', # 4 weights, not +/-1,2,3 sigma pairs
    'MiscInteractionSysts_SBN_v1_C12ToAr40_2p2hScaling_nu',
    'MiscInteractionSysts_SBN_v1_C12ToAr40_2p2hScaling_nubar',
    'MiscInteractionSysts_SBN_v1_nuenuebar_xsec_ratio', # 2 weights
    'MiscInteractionSysts_SBN_v1_nuenumu_xsec_ratio', # 2 weights
    'MiscInteractionSysts_SBN_v1_SPPLowQ2Suppression', # 10 weights, not +/-1,2,3 sigma pairs
    'NOvAStyleNonResPionNorm_SBN_v1_NR_nu_n_CC_2Pi',
    'NOvAStyleNonResPionNorm_SBN_v1_NR_nu_n_CC_3Pi',
    'NOvAStyleNonResPionNorm_SBN_v1_NR_nu_p_CC_2Pi',
    'NOvAStyleNonResPionNorm_SBN_v1_NR_nu_p_CC_3Pi',
    'NOvAStyleNonResPionNorm_SBN_v1_NR_nu_np_CC_1Pi',
    'NOvAStyleNonResPionNorm_SBN_v1_NR_nu_n_NC_1Pi',
    'NOvAStyleNonResPionNorm_SBN_v1_NR_nu_n_NC_2Pi',
    'NOvAStyleNonResPionNorm_SBN_v1_NR_nu_n_NC_3Pi',
    'NOvAStyleNonResPionNorm_SBN_v1_NR_nu_p_NC_1Pi',
    'NOvAStyleNonResPionNorm_SBN_v1_NR_nu_p_NC_2Pi',
    'NOvAStyleNonResPionNorm_SBN_v1_NR_nu_p_NC_3Pi',
    'NOvAStyleNonResPionNorm_SBN_v1_NR_nubar_n_CC_1Pi',
    'NOvAStyleNonResPionNorm_SBN_v1_NR_nubar_n_CC_2Pi',
    'NOvAStyleNonResPionNorm_SBN_v1_NR_nubar_n_CC_3Pi',
    'NOvAStyleNonResPionNorm_SBN_v1_NR_nubar_p_CC_1Pi',
    'NOvAStyleNonResPionNorm_SBN_v1_NR_nubar_p_CC_2Pi',
    'NOvAStyleNonResPionNorm_SBN_v1_NR_nubar_p_CC_3Pi',
    'NOvAStyleNonResPionNorm_SBN_v1_NR_nubar_n_NC_1Pi',
    'NOvAStyleNonResPionNorm_SBN_v1_NR_nubar_n_NC_2Pi',
    'NOvAStyleNonResPionNorm_SBN_v1_NR_nubar_n_NC_3Pi',
    'NOvAStyleNonResPionNorm_SBN_v1_NR_nubar_p_NC_1Pi',
    'NOvAStyleNonResPionNorm_SBN_v1_NR_nubar_p_NC_2Pi',
    'NOvAStyleNonResPionNorm_SBN_v1_NR_nubar_p_NC_3Pi',
]

# == SBN_v1, multisims with 100 universes. Mostly the same parameters as gen2_genie_sbn_v1_multisigma
gen2_genie_sbn_v1_multisim = [
    'GENIEReWeight_SBN_v1_multisim_ZExpAVariationResponse',
    'GENIEReWeight_SBN_v1_multisim_RPA_CCQE',
    'GENIEReWeight_SBN_v1_multisim_CoulombCCQE',
    'GENIEReWeight_SBN_v1_multisim_NormCCMEC',
    'GENIEReWeight_SBN_v1_multisim_NormNCMEC',
    'GENIEReWeight_SBN_v1_multisim_NCELVariationResponse',
    'GENIEReWeight_SBN_v1_multisim_CCRESVariationResponse',
    'GENIEReWeight_SBN_v1_multisim_NCRESVariationResponse',
    'GENIEReWeight_SBN_v1_multisim_NonRESBGvpCC1pi',
    'GENIEReWeight_SBN_v1_multisim_NonRESBGvpCC2pi',
    'GENIEReWeight_SBN_v1_multisim_NonRESBGvpNC1pi',
    'GENIEReWeight_SBN_v1_multisim_NonRESBGvpNC2pi',
    'GENIEReWeight_SBN_v1_multisim_NonRESBGvnCC1pi',
    'GENIEReWeight_SBN_v1_multisim_NonRESBGvnCC2pi',
    'GENIEReWeight_SBN_v1_multisim_NonRESBGvnNC1pi',
    'GENIEReWeight_SBN_v1_multisim_NonRESBGvnNC2pi',
    'GENIEReWeight_SBN_v1_multisim_NonRESBGvbarpCC1pi',
    'GENIEReWeight_SBN_v1_multisim_NonRESBGvbarpCC2pi',
    'GENIEReWeight_SBN_v1_multisim_NonRESBGvbarpNC1pi',
    'GENIEReWeight_SBN_v1_multisim_NonRESBGvbarpNC2pi',
    'GENIEReWeight_SBN_v1_multisim_NonRESBGvbarnCC1pi',
    'GENIEReWeight_SBN_v1_multisim_NonRESBGvbarnCC2pi',
    'GENIEReWeight_SBN_v1_multisim_NonRESBGvbarnNC1pi',
    'GENIEReWeight_SBN_v1_multisim_NonRESBGvbarnNC2pi',
    'GENIEReWeight_SBN_v1_multisim_RDecBR1gamma',
    'GENIEReWeight_SBN_v1_multisim_RDecBR1eta',
    'GENIEReWeight_SBN_v1_multisim_COHVariationResponse',
    'GENIEReWeight_SBN_v1_multisim_DISBYVariationResponse',
    'GENIEReWeight_SBN_v1_multisim_FSI_pi_VariationResponse',
    'GENIEReWeight_SBN_v1_multisim_FSI_N_VariationResponse',
]

# == SBN_v3, sigma variations. Weights are saved in the order +1,-1,+2,-2,+3,-3 sigma (then 0 for ZExp). The ar23p_genie_systematics (SBNNuSyst) names are not in these files
gen2_genie_sbn_v3_multisigma = [
    'CCQETemplateReweight_SBN_v3_SFToLFG_q0bin0',
    'CCQETemplateReweight_SBN_v3_SFToLFG_q0bin1',
    'CCQETemplateReweight_SBN_v3_SFToLFG_q0bin2',
    'CCQETemplateReweight_SBN_v3_SFToLFG_q0bin3',
    'CCQETemplateReweight_SBN_v3_SFToLFG_q0bin4',
    'CCQETemplateReweight_SBN_v3_SFToHF_q0bin0',
    'CCQETemplateReweight_SBN_v3_SFToHF_q0bin1',
    'CCQETemplateReweight_SBN_v3_SFToHF_q0bin2',
    'CCQETemplateReweight_SBN_v3_SFToHF_q0bin3',
    'CCQETemplateReweight_SBN_v3_SFToHF_q0bin4',
    'CCQETemplateReweight_SBN_v3_HFToCRPA_q0bin0',
    'CCQETemplateReweight_SBN_v3_HFToCRPA_q0bin1',
    'CCQETemplateReweight_SBN_v3_HFToCRPA_q0bin2',
    'CCQETemplateReweight_SBN_v3_HFToCRPA_q0bin3',
    'CCQETemplateReweight_SBN_v3_HFToCRPA_q0bin4',
    'QEInterference_SBN_v3_QEIntf_dial_0',
    'QEInterference_SBN_v3_QEIntf_dial_1',
    'QEInterference_SBN_v3_QEIntf_dial_2',
    'QEInterference_SBN_v3_QEIntf_dial_3',
    'QEInterference_SBN_v3_QEIntf_dial_4',
    'QEInterference_SBN_v3_QEIntf_dial_5',
    'GENIEReWeight_SBN_v3_FrG4_N',
    'GENIEReWeight_SBN_v3_FrINCL_N',
    'GENIEReWeight_SBN_v3_FrG4LoE_N',
    'GENIEReWeight_SBN_v3_FrINCLLoE_N',
    'GENIEReWeight_SBN_v3_FrG4M1E_N',
    'GENIEReWeight_SBN_v3_FrINCLM1E_N',
    'GENIEReWeight_SBN_v3_FrG4M2E_N',
    'GENIEReWeight_SBN_v3_FrINCLM2E_N',
    'GENIEReWeight_SBN_v3_FrG4HiE_N',
    'GENIEReWeight_SBN_v3_FrINCLHiE_N',
    'GENIEReWeight_SBN_v3_MFPLoE_N',
    'GENIEReWeight_SBN_v3_MFPM1E_N',
    'GENIEReWeight_SBN_v3_MFPM2E_N',
    'GENIEReWeight_SBN_v3_MFPHiE_N',
    'GENIEReWeight_SBN_v3_FrKin_PiProFix_N',
    'GENIEReWeight_SBN_v3_FrKin_PiProBias_N',
    'ZExpPCAWeighter_SBN_v3_Deut_b1',
    'ZExpPCAWeighter_SBN_v3_Deut_b2',
    'ZExpPCAWeighter_SBN_v3_Deut_b3',
    'ZExpPCAWeighter_SBN_v3_Deut_b4',
    'ZExpPCAWeighter_SBN_v3_MvA_b1',
    'ZExpPCAWeighter_SBN_v3_MvA_b2',
    'ZExpPCAWeighter_SBN_v3_MvA_b3',
    'ZExpPCAWeighter_SBN_v3_MvA_b4',
    'MECq0q3InterpWeighting_SBN_v3_SuSAToVal_MECResponse_q0bin0',
    'MECq0q3InterpWeighting_SBN_v3_SuSAToVal_MECResponse_q0bin1',
    'MECq0q3InterpWeighting_SBN_v3_SuSAToVal_MECResponse_q0bin2',
    'MECq0q3InterpWeighting_SBN_v3_SuSAToVal_MECResponse_q0bin3',
    'MECq0q3InterpWeighting_SBN_v3_SuSAToMar_MECResponse_q0bin0',
    'MECq0q3InterpWeighting_SBN_v3_SuSAToMar_MECResponse_q0bin1',
    'MECq0q3InterpWeighting_SBN_v3_SuSAToMar_MECResponse_q0bin2',
    'MECq0q3InterpWeighting_SBN_v3_SuSAToMar_MECResponse_q0bin3',
    'PionAbsWeighter_SBN_v3_QuasiDeuteronFraction',
]

def geniesyst(f, nuind, multisim_nuniv=100, slim=False, systematics=None, ar23p=False, ar23p_only=False):

    if ar23p:
        systematics_list = ar23p_genie_systematics + regen_systematics
    elif ar23p_only:
        systematics_list = ar23p_genie_systematics
    else:
        systematics_list = regen_systematics
    if systematics is None:
        systematics = systematics_list

    geniewgtdf = getsyst.getsyst(f, systematics, nuind, multisim_nuniv=multisim_nuniv, slim=slim, slimname="GENIE")

    if slim:  # keep only the multiplied "GENIE.univ_" columns
        genie_cols = [c for c in geniewgtdf.columns if c[0] == "GENIE"]
        geniewgtdf = geniewgtdf[genie_cols]
        

    return geniewgtdf
