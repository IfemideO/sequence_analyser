# database.py
# SQLite database to store every analysis performed

import sqlite3
from datetime import datetime

DB_FILE = 'calculations.db'


def init_database():
    """Creates the database and table if they don't already exist."""
    conn = sqlite3.connect(DB_FILE)
    cursor = conn.cursor()
    cursor.execute('''
        CREATE TABLE IF NOT EXISTS analyses (
            id          INTEGER PRIMARY KEY AUTOINCREMENT,
            username    TEXT    NOT NULL,
            input_seq   TEXT    NOT NULL,
            seq_type    TEXT    NOT NULL,
            mrna        TEXT,
            amino_acids TEXT,
            protein_seq TEXT,
            timestamp   DATETIME DEFAULT CURRENT_TIMESTAMP
        )
    ''')
    conn.commit()
    conn.close()


def save_analysis(username, input_seq, seq_type, mrna, amino_acids, protein_seq):
    """Saves one analysis record to the database."""
    conn = sqlite3.connect(DB_FILE)
    cursor = conn.cursor()
    cursor.execute('''
        INSERT INTO analyses (username, input_seq, seq_type, mrna, amino_acids, protein_seq)
        VALUES (?, ?, ?, ?, ?, ?)
    ''', (
        username,
        input_seq,
        seq_type,
        mrna,
        ', '.join(amino_acids) if amino_acids else '',
        protein_seq or ''
    ))
    conn.commit()
    conn.close()


def get_all_records():
    """Returns all saved analyses, newest first."""
    conn = sqlite3.connect(DB_FILE)
    cursor = conn.cursor()
    cursor.execute('SELECT * FROM analyses ORDER BY timestamp DESC')
    records = cursor.fetchall()
    conn.close()
    return records


def get_user_records(username):
    """Returns all records for a specific username."""
    conn = sqlite3.connect(DB_FILE)
    cursor = conn.cursor()
    cursor.execute(
        'SELECT * FROM analyses WHERE username = ? ORDER BY timestamp DESC',
        (username,)
    )
    records = cursor.fetchall()
    conn.close()
    return records


def delete_record(record_id):
    """Deletes a record by its ID. Returns True if deleted, False if not found."""
    conn = sqlite3.connect(DB_FILE)
    cursor = conn.cursor()
    cursor.execute('DELETE FROM analyses WHERE id = ?', (record_id,))
    conn.commit()
    affected = cursor.rowcount
    conn.close()
    return affected > 0