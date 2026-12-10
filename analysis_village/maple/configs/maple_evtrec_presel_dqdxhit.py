# MAPLE MC CV production with the candidate-hit calorimetry table: same as
# maple_evtrec_presel.py (presel + evtrec, calo syst) but WITHOUT the wgt
# table (not needed for the calorimetry studies), plus
# "dqdxhit" -- every collection-plane calo point (full track) of the muon
# candidate and of all candidate protons, with the per-hit position and
# calorimetry (see maple_evt_data_presel_dqdxhit.py), indexed
# (entry, slc, pfp, hit) so it joins onto evt on the (entry, slc) levels.
# make_maple_cand_hit_df reads a table cached by the evt builder, so it must
# come after make_maple_evt_presel_dqdxhit_df in DFS.
from analysis_village.maple.makedf import *

DFS = [make_maple_evt_presel_dqdxhit_df, make_maple_cand_hit_df, make_maple_nudf,
       make_maple_evtrec_df, make_hdrdf, make_triggerdf, make_maple_bnbdf]
NAMES = ["evt", "dqdxhit", "mcnu", "evtrec", "hdr", "trig", "bnb"]
