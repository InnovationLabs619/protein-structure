document.addEventListener('DOMContentLoaded', function() {
    // Initialize 3Dmol viewer
    let viewer = $3Dmol.createViewer("viewer", {
        defaultcolors: $3Dmol.rasmolElementColors,
        backgroundColor: '0xFFFFFF'
    });
    viewer.setStyle({}, {cartoon: {}});
    viewer.zoomTo();
    viewer.render();

    // DOM elements
    const predictionForm = document.getElementById('predictionForm');
    const sequenceInput = document.getElementById('sequenceInput');
    const fastaFileInput = document.getElementById('fastaFile');
    const predictBtn = document.getElementById('predictBtn');
    const downloadPdbBtn = document.getElementById('downloadPdb');
    const downloadFastaBtn = document.getElementById('downloadFasta');
    const predictionInfo = document.getElementById('predictionInfo');
    const downloadSection = document.getElementById('downloadSection');
    const loadingSpinner = document.getElementById('loadingSpinner');
    
    // Style buttons
    const styleCartoonBtn = document.getElementById('styleCartoon');
    const styleStickBtn = document.getElementById('styleStick');
    const styleSphereBtn = document.getElementById('styleSphere');

    // Current prediction data
    let currentPrediction = {
        sequence: '',
        pdbData: '',
        fastaData: '',
        metrics: {}
    };

    // Handle file upload
    fastaFileInput.addEventListener('change', function(e) {
        const file = e.target.files[0];
        if (file) {
            const reader = new FileReader();
            reader.onload = function(e) {
                const content = e.target.result;
                // Simple FASTA parser - extract the first sequence
                const sequence = content.split('\n')
                    .filter(line => !line.startsWith('>'))
                    .join('')
                    .trim();
                sequenceInput.value = sequence;
            };
            reader.readAsText(file);
        }
    });

    // Handle form submission
    predictionForm.addEventListener('submit', async function(e) {
        e.preventDefault();
        
        const sequence = sequenceInput.value.trim();
        if (!sequence) {
            showAlert('Please enter a protein sequence or upload a FASTA file.', 'warning');
            return;
        }
        
        if (!isValidSequence(sequence)) {
            showAlert('Invalid sequence. Please use standard amino acid letters (ACDEFGHIKLMNPQRSTVWY).', 'danger');
            return;
        }
        
        // Show loading state
        predictBtn.disabled = true;
        predictBtn.innerHTML = '<span class="spinner-border spinner-border-sm me-2" role="status" aria-hidden="true"></span>Predicting...';
        loadingSpinner.style.display = 'block';
        
        try {
            // Call the prediction API
            const response = await fetch('/predict', {
                method: 'POST',
                headers: {
                    'Content-Type': 'application/json',
                },
                body: JSON.stringify({ sequence })
            });
            
            if (!response.ok) {
                throw new Error(`Server responded with status ${response.status}`);
            }
            
            const data = await response.json();
            
            // Update current prediction data
            currentPrediction = {
                sequence: sequence,
                pdbData: data.pdb,
                fastaData: `>predicted_sequence\n${sequence}`,
                metrics: {
                    sequenceLength: sequence.length,
                    inferenceTime: data.inference_time,
                    speed: Math.round(sequence.length / data.inference_time * 100) / 100
                }
            };
            
            // Update the 3D visualization
            update3DViewer(data.pdb);
            
            // Update the prediction info
            updatePredictionInfo();
            
            // Show download section
            downloadSection.style.display = 'block';
            
            // Show success message
            showAlert('Structure prediction completed successfully!', 'success');
            
        } catch (error) {
            console.error('Prediction error:', error);
            showAlert(`Error: ${error.message}`, 'danger');
        } finally {
            // Reset button state
            predictBtn.disabled = false;
            predictBtn.innerHTML = '<i class="fas fa-bolt me-2"></i>Predict Structure';
            loadingSpinner.style.display = 'none';
        }
    });

    // Handle download PDB
    downloadPdbBtn.addEventListener('click', function(e) {
        e.preventDefault();
        if (currentPrediction.pdbData) {
            downloadFile('predicted_structure.pdb', currentPrediction.pdbData);
        }
    });

    // Handle download FASTA
    downloadFastaBtn.addEventListener('click', function(e) {
        e.preventDefault();
        if (currentPrediction.fastaData) {
            downloadFile('sequence.fasta', currentPrediction.fastaData);
        }
    });

    // Style buttons
    styleCartoonBtn.addEventListener('click', () => setViewerStyle('cartoon'));
    styleStickBtn.addEventListener('click', () => setViewerStyle('stick'));
    styleSphereBtn.addEventListener('click', () => setViewerStyle('sphere'));

    // Helper functions
    function isValidSequence(sequence) {
        return /^[ACDEFGHIKLMNPQRSTVWY]+$/i.test(sequence);
    }

    function update3DViewer(pdbData) {
        // Clear previous model
        viewer.removeAllModels();
        
        // Add new model
        viewer.addModel(pdbData, 'pdb');
        
        // Get the model and atom count
        const model = viewer.getModel();
        const atomCount = model.selectedAtoms({}).length;
        
        // Style the model with color spectrum from blue to red
        const chain = {}; // To store chain information
        
        // First pass: get chain and residue information
        model.eachAtom(function(atom) {
            if (!chain[atom.chain]) {
                chain[atom.chain] = {
                    minResi: atom.resi,
                    maxResi: atom.resi
                };
            } else {
                if (atom.resi < chain[atom.chain].minResi) chain[atom.chain].minResi = atom.resi;
                if (atom.resi > chain[atom.chain].maxResi) chain[atom.chain].maxResi = atom.resi;
            }
        });
        
        // Second pass: color by residue position in chain
        model.setStyle({}, {
            cartoon: {
                colorfunc: function(atom) {
                    const c = chain[atom.chain];
                    if (!c) return 'gray';
                    
                    // Calculate position in chain (0 to 1)
                    const pos = (atom.resi - c.minResi) / (c.maxResi - c.minResi);
                    
                    // Create gradient from blue (0) to red (1)
                    const r = Math.round(255 * pos);
                    const g = 0;
                    const b = Math.round(255 * (1 - pos));
                    
                    return `rgb(${r},${g},${b})`;
                },
                arrows: true,
                tubes: true,
                thickness: 0.5,
                width: 0.8
            }
        });
        
        // Add some ambient occlusion for better depth perception
        viewer.setViewStyle({style: 'outline', color: 'lightgrey', width: 0.5});
        viewer.setBackgroundColor(0xffffffff);
        
        // Zoom to fit the model with some padding
        viewer.zoomTo();
        viewer.zoom(0.8);
        viewer.render();
        
        // Add spin animation
        viewer.spin(0.01);
    }

    function setViewerStyle(style) {
        // Get the current model to preserve chain information
        const model = viewer.getModel();
        const chain = {};
        
        // If we're switching to cartoon, we need to reapply the color gradient
        if (style === 'cartoon' && model) {
            // First pass: get chain information
            model.eachAtom(function(atom) {
                if (!chain[atom.chain]) {
                    chain[atom.chain] = {
                        minResi: atom.resi,
                        maxResi: atom.resi
                    };
                } else {
                    if (atom.resi < chain[atom.chain].minResi) chain[atom.chain].minResi = atom.resi;
                    if (atom.resi > chain[atom.chain].maxResi) chain[atom.chain].maxResi = atom.resi;
                }
            });
            
            // Apply cartoon style with gradient
            model.setStyle({}, {
                cartoon: {
                    colorfunc: function(atom) {
                        const c = chain[atom.chain];
                        if (!c) return 'gray';
                        
                        const pos = (atom.resi - c.minResi) / (c.maxResi - c.minResi);
                        const r = Math.round(255 * pos);
                        const g = 0;
                        const b = Math.round(255 * (1 - pos));
                        
                        return `rgb(${r},${g},${b})`;
                    },
                    arrows: true,
                    tubes: true,
                    thickness: 0.5,
                    width: 0.8
                }
            });
        } else {
            // For other styles (stick, sphere), use default coloring
            viewer.setStyle({}, {[style]: {}});
        }
        
        viewer.render();
        
        // Update active button
        [styleCartoonBtn, styleStickBtn, styleSphereBtn].forEach(btn => {
            btn.classList.remove('active');
        });
        
        switch(style) {
            case 'cartoon':
                styleCartoonBtn.classList.add('active');
                break;
            case 'stick':
                styleStickBtn.classList.add('active');
                break;
            case 'sphere':
                styleSphereBtn.classList.add('active');
                break;
        }
    }

    function updatePredictionInfo() {
        const { metrics } = currentPrediction;
        
        predictionInfo.innerHTML = `
            <div class="row g-3">
                <div class="col-6">
                    <div class="prediction-metric text-center">
                        <div class="metric-value">${metrics.sequenceLength}</div>
                        <div class="metric-label">Residues</div>
                    </div>
                </div>
                <div class="col-6">
                    <div class="prediction-metric text-center">
                        <div class="metric-value">${metrics.inferenceTime.toFixed(2)}s</div>
                        <div class="metric-label">Inference Time</div>
                    </div>
                </div>
                <div class="col-12">
                    <div class="prediction-metric text-center">
                        <div class="metric-value">${metrics.speed}</div>
                        <div class="metric-label">Residues/Second</div>
                    </div>
                </div>
                <div class="col-12">
                    <div class="sequence-display">
                        <small>${formatSequence(currentPrediction.sequence)}</small>
                    </div>
                </div>
            </div>
        `;
    }

    function formatSequence(sequence) {
        // Split sequence into chunks of 10 characters
        const chunkSize = 10;
        const chunks = [];
        
        for (let i = 0; i < sequence.length; i += chunkSize) {
            chunks.push(sequence.slice(i, i + chunkSize));
        }
        
        // Join with spaces between chunks of 10
        return chunks.join(' ');
    }

    function downloadFile(filename, content) {
        const element = document.createElement('a');
        element.setAttribute('href', 'data:text/plain;charset=utf-8,' + encodeURIComponent(content));
        element.setAttribute('download', filename);
        element.style.display = 'none';
        document.body.appendChild(element);
        element.click();
        document.body.removeChild(element);
    }

    function showAlert(message, type = 'info') {
        // Remove any existing alerts
        const existingAlert = document.querySelector('.alert');
        if (existingAlert) {
            existingAlert.remove();
        }
        
        const alertDiv = document.createElement('div');
        alertDiv.className = `alert alert-${type} alert-dismissible fade show`;
        alertDiv.role = 'alert';
        alertDiv.innerHTML = `
            ${message}
            <button type="button" class="btn-close" data-bs-dismiss="alert" aria-label="Close"></button>
        `;
        
        // Insert after the navbar
        const navbar = document.querySelector('.navbar');
        navbar.parentNode.insertBefore(alertDiv, navbar.nextSibling);
        
        // Auto-dismiss after 5 seconds
        setTimeout(() => {
            const bsAlert = new bootstrap.Alert(alertDiv);
            bsAlert.close();
        }, 5000);
    }

    // Initialize tooltips
    const tooltipTriggerList = [].slice.call(document.querySelectorAll('[data-bs-toggle="tooltip"]'));
    tooltipTriggerList.map(function (tooltipTriggerEl) {
        return new bootstrap.Tooltip(tooltipTriggerEl);
    });

    // Set initial style
    setViewerStyle('cartoon');
});
