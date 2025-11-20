import subprocess



ts = [3,4,5]
sds = list(range(30))          # 0 through 29
error_rates = [0.01, 0.10, 0.20]

for ncells in ["10000"]:
    for t in ts:
        for sd in sds:
            for er in error_rates:

                cmd = [
                    "python", "../src/generate_scistree_input.py",
                    "-t", str(t),
                    "--sd", str(sd),
                    "-rd", "25",
                    "--ado", "15",
                    "--ncells", ncells,
                    "-o", "simulations_rare_0.05/ground_truth_rc/",
                    "--error-rate", str(er),
                    "--nmutations", "10"
                ]

                print("Running:", " ".join(cmd))
                subprocess.run(cmd, check=True)
