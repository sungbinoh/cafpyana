# MAPLE evt production, data, with the candidate-hit calorimetry table: same as
# maple_evt_data_presel.py, plus "dqdxhit" -- every collection-plane calo point
# (full track) of the muon candidate and of all candidate protons, with the
# per-hit position and calorimetry (x/y/z/rr, dqdx, dedx, dedx_redo, pitch,
# integral, sumadc, t, wire, tpc, efield, phi, width, mult, start, end, channel)
# and the is_mu_cand / is_prot_cand flags, indexed (entry, slc, pfp, hit) so it
# joins onto evt on the (entry, slc) levels.
# make_maple_cand_hit_df reads a table cached by the evt builder, so it must
# come after make_maple_evt_presel_data_dqdxhit_df in DFS.
from analysis_village.maple.makedf import *

DFS = [make_maple_evt_presel_data_dqdxhit_df, make_maple_cand_hit_df, make_hdrdf, make_triggerdf, make_maple_bnbdf]
NAMES = ["evt", "dqdxhit", "hdr", "trig", "bnb"]
