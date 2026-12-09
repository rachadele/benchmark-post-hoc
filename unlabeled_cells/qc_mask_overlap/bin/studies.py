"""Study sets and Gemma input directories per organism, shared by the bin/ scripts."""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2] / "lib"))
import paths  # noqa: E402  path roots: config/paths.env
GD = f"{paths.WORKSPACE}/get_gemma_data.nf"
ORGANISMS = {
    # the seven mouse benchmarking studies
    "mus_musculus": {"gemma_dir": f"{GD}/study_names_mouse.txt_author_true_process_samples_true",
                     "studies": ["GSE124952", "GSE181021.2", "GSE185454", "GSE199460.2", "GSE214244.1",
                                 "GSE247339.1", "GSE247339.2"]},
    # human benchmarking studies that have barcodes without author labels (results/homo_sapiens/label_coverage)
    "homo_sapiens": {"gemma_dir": f"{GD}/all_homo_sapiens_samples",
                     "studies": ["GSE180670", "GSE211870", "GSE157827", "GSE237718"]},
}


def add_organism_args(ap):
    ap.add_argument("--organism", default="mus_musculus", choices=sorted(ORGANISMS))
    ap.add_argument("--gemma-dir", help="get_gemma_data outdir (default: per organism)")
    ap.add_argument("--studies", nargs="*", help="default: per organism")


def resolve(args):
    o = ORGANISMS[args.organism]
    return args.gemma_dir or o["gemma_dir"], args.studies or o["studies"]


if __name__ == "__main__":  # used by main.nf: print gemma dir and studies for an organism
    import sys
    o = ORGANISMS[sys.argv[1]]
    print(o["gemma_dir"]); print(" ".join(o["studies"]))
