# Protein Structure Prediction with ESMFold

This project predicts the 3D structure of proteins from amino acid sequences using Meta's ESMFold model.

## Setup

1. Create a virtual environment (recommended):
   ```bash
   python -m venv venv
   source venv/bin/activate  # On Windows: venv\Scripts\activate
   ```

2. Install dependencies:
   ```bash
   pip install -r requirements.txt
   ```

## Usage

### Command Line Interface

```bash
# Predict from a sequence
python predict_structure.py --sequence "MGLSDGEWQLVLNVWGKVEADIPGHGQEVLIRLFKGHPETLEKFDKFKHLKSEDEMKASEDLKKHGATVLTALGGILKKKGHHEAEIKPLAQSHATKHKIPVKYLEFISECIIQVLQSKHPGDFGADAQGAMNKALELFRKDIAAKYKELGYQG"

# Predict from a FASTA file
python predict_structure.py --input_file example.fasta

# Specify output directory
python predict_structure.py --sequence "SEQUENCE" --output_dir my_results
```

### As a Python Module

```python
from predict_structure import ProteinStructurePredictor

# Initialize predictor
predictor = ProteinStructurePredictor()

# Predict structure
sequence = "MGLSDGEWQLVLNVWGKVEADIPGHGQEVLIRLFKGHPETLEKFDKFKHLKSEDEMKASEDLKKHGATVLTALGGILKKKGHHEAEIKPLAQSHATKHKIPVKYLEFISECIIQVLQSKHPGDFGADAQGAMNKALELFRKDIAAKYKELGYQG"
pdb_str, inference_time = predictor.predict(sequence)

# Visualize
view = predictor.visualize_structure(pdb_str)
view.show()

# Save results
results = predictor.save_results(sequence, pdb_str)
```

## Output

- PDB file: Contains the 3D coordinates of the predicted structure
- FASTA file: Contains the input sequence
- Interactive 3D visualization of the predicted structure

## Requirements

- Python 3.8+
- PyTorch (with CUDA support recommended)
- See `requirements.txt` for full dependencies

## Note

- The first run will download the ESMFold model (several GB)
- For best performance, use a GPU-enabled environment
- Sequences longer than 500 residues may take significant time to process
