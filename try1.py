import psi4

psi4.set_memory('8 GB')
psi4.set_output_file('bta_dft_corrosion.dat')
psi4.set_num_threads(8)

bta_geometry = """
0 1
C   1.18956   0.75114   0.00002
C  -0.18182   0.99960   0.00007
C  -1.07062  -0.10323   0.00005
C  -0.55171  -1.39162  -0.00002
C   0.82283  -1.61117  -0.00007
C   1.70678  -0.52844  -0.00005
H   1.86873   1.59477   0.00004
H  -1.22915  -2.25997  -0.00003
H   1.22384  -2.61755  -0.00012
H   2.77884  -0.69742  -0.00008
N  -0.89274   2.20367   0.00013
N  -2.18955   2.02324   0.00014
N  -2.34213   0.65582   0.00009
H  -0.42850   3.10234   0.00016
"""

molecule = psi4.geometry(bta_geometry)

# ADD THIS BACK
psi4.set_options({
    'basis': '6-31G(d)',      # faster first run
    'reference': 'rhf'
})

# gas phase optimization
energy_opt, wfn_opt = psi4.optimize(
    'b3lyp',
    molecule=molecule,
    return_wfn=True
)

# solvent calculation
psi4.set_options({
    'pcm': True,
    'pcm_scf_type': 'total'
})

psi4.pcm_helper("""
Units = Angstrom

Medium {
    SolverType = IEFPCM
    Solvent = Water
}

Cavity {
    Type = GePol
    Area = 1.0
}
""")

energy_pcm, wfn_pcm = psi4.energy(
    'b3lyp',
    molecule=molecule,
    return_wfn=True
)

# use PCM wavefunction
epsilon_a = wfn_pcm.epsilon_a()
nalpha = wfn_pcm.nalpha()

homo = epsilon_a.get(nalpha-1)
lumo = epsilon_a.get(nalpha)

hartree_to_ev = 27.211386

homo_ev = homo * hartree_to_ev
lumo_ev = lumo * hartree_to_ev

print("HOMO =", homo_ev)
print("LUMO =", lumo_ev)
print("Gap =", lumo_ev - homo_ev)