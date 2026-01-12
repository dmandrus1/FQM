#!/usr/bin/env python3
"""
Browser-based GUI for MLIP workflows.
Run with: python mlip_gui.py
Then open: http://localhost:5000
"""

from flask import Flask, render_template, request, jsonify
import subprocess
import os
import threading
import queue
from pathlib import Path

app = Flask(__name__)

# Store output from running processes
output_queue = queue.Queue()
current_process = None
process_lock = threading.Lock()


@app.route('/')
def index():
    """Main page with all tools."""
    return render_template('index.html')


@app.route('/run_download', methods=['POST'])
def run_download():
    """Run download_cifs_for_pd.py"""
    data = request.json
    elements = data.get('elements', '').strip().split()
    out_dir = data.get('out_dir', '')
    api_key = data.get('api_key', os.environ.get('MP_API_KEY', ''))
    conventional = data.get('conventional', False)
    dedupe = data.get('dedupe', False)
    
    if len(elements) < 2:
        return jsonify({'error': 'Please provide at least 2 elements'}), 400
    
    cmd = ['python', 'download_cifs_for_pd.py'] + elements
    
    if out_dir:
        cmd.extend(['--out', out_dir])
    if api_key:
        cmd.extend(['--api-key', api_key])
    if conventional:
        cmd.append('--conventional')
    if dedupe:
        cmd.append('--dedupe-formula')
    
    return run_command(cmd, "Download CIFs")


@app.route('/run_replace', methods=['POST'])
def run_replace():
    """Run replace_element_in_cif.py"""
    data = request.json
    input_cif = data.get('input_cif', '')
    from_elem = data.get('from_elem', '').strip()
    to_elem = data.get('to_elem', '').strip()
    output_cif = data.get('output_cif', '')
    conventional = data.get('conventional', False)
    
    if not all([input_cif, from_elem, to_elem]):
        return jsonify({'error': 'Please provide input CIF, from element, and to element'}), 400
    
    cmd = ['python', 'replace_element_in_cif.py', input_cif, from_elem, to_elem]
    
    if output_cif:
        cmd.extend(['-o', output_cif])
    if conventional:
        cmd.append('--conventional')
    
    return run_command(cmd, "Replace Element")


@app.route('/run_relax', methods=['POST'])
def run_relax():
    """Run batch_relax_to_csv_mac.py"""
    data = request.json
    input_dir = data.get('input_dir', '')
    output_csv = data.get('output_csv', '')
    model = data.get('model', 'uma-s-1p1')
    fmax = data.get('fmax', 0.05)
    steps = data.get('steps', 500)
    pressure = data.get('pressure', 0.0)
    device = data.get('device', 'cpu')
    outputs_dir = data.get('outputs_dir', 'outputs_batch')
    pattern = data.get('pattern', '*.cif')
    
    if not all([input_dir, output_csv]):
        return jsonify({'error': 'Please provide input directory and output CSV path'}), 400
    
    cmd = [
        'python', 'batch_relax_to_csv_mac.py',
        input_dir, output_csv,
        '--model', model,
        '--fmax', str(fmax),
        '--steps', str(steps),
        '--pressure', str(pressure),
        '--device', device,
        '--outputs', outputs_dir,
        '--pattern', pattern
    ]
    
    return run_command(cmd, "Batch Relax")


@app.route('/run_phasediagram', methods=['POST'])
def run_phasediagram():
    """Run make_phase_diagram_from_csv.py"""
    data = request.json
    csv_file = data.get('csv_file', '')
    elements = data.get('elements', '').strip().split()
    only_converged = data.get('only_converged', False)
    min_atoms = data.get('min_atoms', '')
    max_atoms = data.get('max_atoms', '')
    label = data.get('label', 'pd_plot.png')
    out_dir = data.get('out_dir', '')
    no_plot = data.get('no_plot', False)
    
    if not csv_file:
        return jsonify({'error': 'Please provide input CSV file'}), 400
    
    cmd = ['python', 'make_phase_diagram_from_csv.py', csv_file]
    
    if elements:
        cmd.extend(['--elements'] + elements)
    if only_converged:
        cmd.append('--only-converged')
    if min_atoms:
        cmd.extend(['--min-atoms', str(min_atoms)])
    if max_atoms:
        cmd.extend(['--max-atoms', str(max_atoms)])
    if label:
        cmd.extend(['--label', label])
    if out_dir:
        cmd.extend(['-o', out_dir])
    if no_plot:
        cmd.append('--no-plot')
    
    return run_command(cmd, "Phase Diagram")


def run_command(cmd, job_name):
    """Execute a command in a separate thread and stream output."""
    global current_process
    
    with process_lock:
        if current_process and current_process.poll() is None:
            return jsonify({'error': 'Another job is already running'}), 409
    
    def run():
        global current_process
        try:
            output_queue.put(f"\n{'='*60}\n")
            output_queue.put(f"Starting: {job_name}\n")
            output_queue.put(f"Command: {' '.join(cmd)}\n")
            output_queue.put(f"{'='*60}\n\n")
            
            current_process = subprocess.Popen(
                cmd,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                text=True,
                bufsize=1,
                cwd=os.path.dirname(os.path.abspath(__file__))
            )
            
            for line in current_process.stdout:
                output_queue.put(line)
            
            current_process.wait()
            
            if current_process.returncode == 0:
                output_queue.put(f"\n✓ {job_name} completed successfully!\n")
            else:
                output_queue.put(f"\n✗ {job_name} failed with exit code {current_process.returncode}\n")
        
        except Exception as e:
            output_queue.put(f"\nError running {job_name}: {str(e)}\n")
        
        finally:
            current_process = None
    
    thread = threading.Thread(target=run)
    thread.daemon = True
    thread.start()
    
    return jsonify({'status': 'started', 'message': f'{job_name} started'})


@app.route('/get_output')
def get_output():
    """Stream output from running processes."""
    lines = []
    try:
        while True:
            lines.append(output_queue.get_nowait())
    except queue.Empty:
        pass
    
    return jsonify({'output': ''.join(lines)})


if __name__ == '__main__':
    print("\n" + "="*60)
    print("MLIP Workflow GUI")
    print("="*60)
    print("\nStarting server...")
    print("Open your browser and go to: http://localhost:5000")
    print("\nPress Ctrl+C to stop the server")
    print("="*60 + "\n")
    
    app.run(debug=True, port=5000, threaded=True)
