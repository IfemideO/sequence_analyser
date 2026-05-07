# app.py
# Flask web application — same logic as the GUI, browser-based

from flask import Flask, render_template, request, jsonify
import os

from biology import (
    clean_sequence, detect_sequence, transcribe,
    translate, build_polypeptide, characterise_protein, lookup_uniprot
)
from database import init_database, save_analysis, get_all_records, delete_record

app = Flask(__name__)
app.config['UPLOAD_FOLDER'] = 'static/uploads'
os.makedirs(app.config['UPLOAD_FOLDER'], exist_ok=True)

init_database()


@app.route('/')
def index():
    return render_template('index.html')


@app.route('/analyse', methods=['POST'])
def analyse():
    """Main analysis endpoint. Receives sequence + options, returns full pipeline results."""
    data     = request.json
    username = data.get('username', '').strip()
    raw_seq  = data.get('sequence', '').strip()
    strand   = data.get('strand', 'non-template')

    if not username:
        return jsonify({'error': 'Username is required.'}), 400
    if not raw_seq:
        return jsonify({'error': 'Sequence is required.'}), 400

    seq = clean_sequence(raw_seq)

    # Run the full pipeline
    detection = detect_sequence(seq)
    if not detection.get('valid'):
        return jsonify({'step': 'detection', 'detection': detection})

    trans_result = transcribe(seq, strand, detection['type'])
    mrna         = trans_result['mrna']

    trans_data   = translate(mrna)
    amino_acids  = trans_data['amino_acids']

    poly_data    = build_polypeptide(amino_acids)
    prot_data    = characterise_protein(amino_acids)

    # Save to database
    save_analysis(
        username=username,
        input_seq=seq,
        seq_type=detection['type'],
        mrna=mrna,
        amino_acids=amino_acids,
        protein_seq=prot_data['one_letter_seq'] if prot_data else ''
    )

    return jsonify({
        'detection':    detection,
        'transcription': trans_result,
        'translation':  trans_data,
        'polypeptide':  poly_data,
        'protein':      prot_data
    })


@app.route('/db_lookup', methods=['POST'])
def db_lookup():
    """Separate endpoint for UniProt lookup (can take a few seconds)."""
    data   = request.json
    seq    = data.get('one_letter_seq', '')
    result = lookup_uniprot(seq)
    return jsonify(result)


@app.route('/upload_sequence', methods=['POST'])
def upload_sequence():
    """Handles sequence file uploads (.txt, .fasta)."""
    if 'file' not in request.files:
        return jsonify({'error': 'No file uploaded'}), 400
    file = request.files['file']
    content = file.read().decode('utf-8')
    return jsonify({'content': content})


@app.route('/history')
def history():
    """Returns all saved analyses as JSON."""
    records = get_all_records()
    formatted = []
    for rec in records:
        id_, username, inp, stype, mrna, aas, prot, ts = rec
        formatted.append({
            'id': id_, 'username': username,
            'input_seq': inp[:50] + '...' if len(inp) > 50 else inp,
            'seq_type': stype, 'protein_seq': prot, 'timestamp': ts
        })
    return jsonify(formatted)


@app.route('/delete/<int:record_id>', methods=['DELETE'])
def delete(record_id):
    success = delete_record(record_id)
    return jsonify({'success': success})


if __name__ == '__main__':
    port = int(os.environ.get('PORT', 5000))
    app.run(host='0.0.0.0', port=port, debug=False)