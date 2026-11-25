def get_r1(wc):
    try:
        return config["samples"][wc.sample]["R1"]
    except KeyError:
        raise ValueError(f"Missing R1 for sample {wc.sample}")

def get_r2(wc):
    try:
        return config["samples"][wc.sample]["R2"]
    except KeyError:
        raise ValueError(f"Missing R2 for sample {wc.sample}")

def get_l1(wc):
    try:
        return config["samples"][wc.sample]["L1"]
    except KeyError:
        raise ValueError(f"Missing L1 for sample {wc.sample}")

def get_ref(wc):
    try:
        return config["samples"][wc.sample]["reference_fasta"]
    except KeyError:
        raise ValueError(f"Missing reference_fasta for sample {wc.sample}")
    
def get_genus(wc):
    try:
        return config["samples"][wc.sample]["genus"]
    except KeyError:
        raise ValueError(f"Missing genus for sample {wc.sample}")

def get_species(wc):
    try:
        return config["samples"][wc.sample]["species"]
    except KeyError:
        raise ValueError(f"Missing species for sample {wc.sample}")