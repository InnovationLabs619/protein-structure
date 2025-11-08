import os
import time
from pathlib import Path
from flask import Flask, render_template, request, jsonify, send_from_directory
from predict_structure import ProteinStructurePredictor

app = Flask(__name__)

# Initialize the predictor
predictor = ProteinStructurePredictor()

# Ensure the results directory exists
os.makedirs('results', exist_ok=True)

@app.route('/')
def index():
    return render_template('index.html')

@app.route('/predict', methods=['POST'])
def predict():
    try:
        data = request.get_json()
        sequence = data.get('sequence', '').strip()
        
        if not sequence:
            return jsonify({'error': 'No sequence provided'}), 400
        
        # Make prediction
        pdb_str, inference_time = predictor.predict(sequence)
        
        return jsonify({
            'pdb': pdb_str,
            'inference_time': inference_time
        })
        
    except Exception as e:
        return jsonify({'error': str(e)}), 500

if __name__ == '__main__':
    try:
        print("Starting server...")
        app.run(host='0.0.0.0', port=5000, debug=True)
    except Exception as e:
        print(f"Error starting server: {e}")
