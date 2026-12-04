
#!/usr/bin/env python3

# Import standard libraries
import argparse
from pathlib import Path
from itertools import combinations
import ROOT

# Important constants (GeV)
ECM = 240 # Center of mass energy
MZ = 91.1876 # Z boson mass
MH = 125.0 # Higgs boson mass

# ============================================================
# Auxiliary functions
# ============================================================

# Get the four-vector of a particle given its momentum, polar angle, azimuthal angle, and energy.
def four_vector(p, theta, phi, energy):

    momentum = ROOT.TVector3()
    momentum.SetMagThetaPhi(p, theta, phi)

    return ROOT.TLorentzVector(momentum, energy)


# Build a list of four-vectors for a given object type (Muon, Electron, Tau, Jet) from the tree.
def get_objects(row, name):

    objects = []

    for i in range(len(getattr(row, name + "_P"))):

        p4 = four_vector(
            getattr(row, name + "_P")[i],
            getattr(row, name + "_Theta")[i],
            getattr(row, name + "_Phi")[i],
            getattr(row, name + "_E")[i]
        )

        objects.append(p4)

    return objects

# Save histograms/images to output directory
def save_histograms(histos, output):

    output.mkdir(parents=True, exist_ok=True)

    canvas = ROOT.TCanvas("canvas", "", 800, 600)

    for name, hist in histos.items():

        canvas.Clear()

        hist.SetLineWidth(2)
        hist.SetLineColor(ROOT.kBlue + 1)

        hist.Draw("COLZ" if hist.GetDimension() == 2 else "HIST")

        canvas.SaveAs(str(output / (name + ".png")))

    outfile = ROOT.TFile.Open(
        str(output / "histograms.root"), "RECREATE"
    )

    for hist in histos.values():
        hist.Write()

    outfile.Close()


# ============================================================
# Main analysis function
# ============================================================

def main():

    # Argument parsing
    parser = argparse.ArgumentParser()

    parser.add_argument("-f", "--inputfile", required=True)
    parser.add_argument("-o", "--output", default="plots")
    parser.add_argument("--max-events", type=int, default=-1)

    args = parser.parse_args()

    ROOT.gROOT.SetBatch(True)
    ROOT.gStyle.SetOptStat(0)
    ROOT.TH1.AddDirectory(False)

    source = ROOT.TFile.Open(args.inputfile)

    if not source or source.IsZombie():
        raise RuntimeError("Cannot open input file")

    tree = source.Get("outtree")

    if not tree:
        raise RuntimeError("Cannot find outtree")

    # Initial state: e+e- collision at 240 GeV
    initial_state = ROOT.TLorentzVector(0, 0, 0, ECM)

    # ========================================================
    # 1. Define your histograms
    # ========================================================

    histos = {}

    histos["nMuons"] = ROOT.TH1F(
        "nMuons", ";Number of muons;Events",
        10, -0.5, 9.5
    )

    histos["Muon_P"] = ROOT.TH1F(
        "Muon_P", ";Muon momentum [GeV];Muons",
        120, 0, 120
    )

    # TODO: Define the remaining histograms.
    #
    # Object multiplicities
    # Leading muon momentum
    # Z candidate mass
    # Higgs visible mass
    # Recoil mass
    # Angular variables
    # Event categories

    # ========================================================
    # 2. Define your event counters
    # ========================================================

    counters = {
        "All events": 0,
        "At least one muon": 0,
        "Higgs candidate": 0,
        "Z candidate": 0,
        "Final selection": 0
    }

    # ========================================================
    # Event loop
    # ========================================================

    for iev, row in enumerate(tree):

        if args.max_events >= 0 and iev >= args.max_events:
            break

        counters["All events"] += 1

        # ----------------------------------------------------
        # 3. Read the objects
        # ----------------------------------------------------

        muons = get_objects(row, "Muon")
        electrons = get_objects(row, "Electron")
        taus = get_objects(row, "Tau")
        jets = get_objects(row, "Jet")

        muon_charge = list(row.Muon_Charge)
        electron_charge = list(row.Electron_Charge)
        tau_charge = list(row.Tau_Charge)

        jet_id = list(row.Jet_ID)
        jet_tau_overlap = list(row.Jet_TauOverlap)

        # The position of an object in each list corresponds
        # to its original index in the tree.

        histos["nMuons"].Fill(len(muons))

        for muon in muons:
            histos["Muon_P"].Fill(muon.P())

        # TODO: Fill the remaining inclusive histograms.

        # ----------------------------------------------------
        # 4. Identify the objects of interest
        # ----------------------------------------------------

        if len(muons) == 0:
            continue

        counters["At least one muon"] += 1

        # TODO: Identify the leading muon.
        #
        # Is the highest-momentum muon always the muon
        # coming directly from the Higgs?

        leading_muon_index = None

        # TODO: Select the jets that could be associated
        # with a hadronic Z decay.
        #
        # What is the meaning of Jet_ID?
        # What is the meaning of Jet_TauOverlap?
        # Can a jet contain a Higgs decay product?

        hadronic_jet_indices = []

        # ----------------------------------------------------
        # 5. Build Higgs hypotheses
        # ----------------------------------------------------

        higgs_candidates = []

        # TODO: Consider all possible Higgs decay channels:
        #
        # H -> mu tau_h
        # H -> mu e + neutrinos
        # H -> mu mu + neutrinos
        #
        # Build the possible combinations.
        # Apply charge conservation.
        # Keep the indices of the selected objects.
        #
        # Decide how to rank the candidates.
        #
        # Do not use the generator truth!

        # Suggested candidate format:
        #
        # {
        #     "channel": "mutauh",
        #     "p4": ...,
        #     "objects": [("Muon", i), ("Tau", j)],
        #     "score": ...
        # }

        # ----------------------------------------------------
        # 6. Build Z hypotheses
        # ----------------------------------------------------

        z_candidates = []

        # TODO: Consider the possible Z decay channels:
        #
        # Z -> ee
        # Z -> mumu
        # Z -> tau_h tau_h
        # Z -> jj
        #
        # Can other tau decay modes be included?
        # What happens for Z -> neutrinos?
        #
        # Decide how to rank the candidates.
        # Keep the indices of their daughters.

        # ----------------------------------------------------
        # 7. Assign objects to the Higgs and the Z
        # ----------------------------------------------------

        best_higgs = None
        best_z = None

        # TODO: Select the best combination of H and Z.
        #
        # Can the same object be used for both bosons?
        # Can two different objects share constituents?
        #
        # Should the Higgs or the Z be selected first?
        #
        # Can we keep a Higgs candidate without a Z?

        if best_higgs is not None:
            counters["Higgs candidate"] += 1

        if best_z is not None:
            counters["Z candidate"] += 1

        # ----------------------------------------------------
        # 8. Categorize the event
        # ----------------------------------------------------

        h_channel = "unclassified"
        z_channel = "unclassified"

        # TODO: Assign a category to the event.
        #
        # The categories should be mutually exclusive.
        #
        # Decide what to do with events without
        # a visible Z candidate.

        # ----------------------------------------------------
        # 9. Calculate physics observables
        # ----------------------------------------------------

        # TODO: Higgs visible mass
        #
        # TODO: Z visible mass
        #
        # TODO: Recoil mass against the Z
        #
        # TODO: Opening angle between the Higgs daughters
        #
        # TODO: Momentum of the Higgs muon
        #
        # TODO: Approximate missing momentum
        #
        # WARNING:
        # Do not sum jets, muons, electrons and taus
        # directly. Their constituents can overlap.
        #
        # Study whether the sum of the stored jets
        # provides a good approximation to the visible
        # four-momentum of the event.

        # ----------------------------------------------------
        # 10. Apply your event selection
        # ----------------------------------------------------

        passes_selection = False

        # TODO: Define a signal selection.
        #
        # Which variables are useful?
        # Should the selection depend on the category?
        #
        # Study the distributions before choosing cuts.

        if passes_selection:

            counters["Final selection"] += 1

            # TODO: Fill the final histograms.

        # ----------------------------------------------------
        # 11. Validate the analysis
        # ----------------------------------------------------

        # TODO: Compare your selected Z channel with
        # row.TrueZ_decayPDG.
        #
        # TODO: Compare your Higgs candidate mass with
        # row.TrueH_Mass.
        #
        # Generator information must only be used
        # for validation, not for event selection.

    # ========================================================
    # Results
    # ========================================================

    print("\nEVENT COUNTERS")
    print("-" * 50)

    for name, count in counters.items():

        total = counters["All events"]
        fraction = count / total if total else 0.

        print(f"{name:25s} {count:10d} {fraction:10.4f}")

    save_histograms(histos, Path(args.output))

    source.Close()


if __name__ == "__main__":
    main()
