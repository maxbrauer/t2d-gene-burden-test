#!/usr/bin/env python3
"""
T2D Gene Burden Test — Dashboard Server
"""
import json
from pathlib import Path
from dataclasses import asdict
from flask import Flask, jsonify, request, send_file, send_from_directory
from flask_cors import CORS
from burden_test import load_database, run_burden_tests, DB_PATH

app = Flask(__name__, static_folder="static")
CORS(app)
db = load_database()

@app.route("/")
def index():
    return send_file("index.html")

@app.route("/dashboard")
def dashboard():
    return send_file("dashboard.html")

@app.route("/static/<path:f>")
def static_files(f):
    return send_from_directory("static", f)

@app.route("/api/database")
def get_database():
    return jsonify(db)

@app.route("/api/genes")
def get_genes():
    return jsonify({"genes": [{"gene":g["gene"],"full_name":g["full_name"],"chromosome":g["chromosome"],"pathway":g["pathway"],"color":g["color"],"n_variants":len(g["variants"]),"t2d_relevance":g["t2d_relevance"],"function":g["function"],"burden_result":g["burden_result"]} for g in db["genes"]]})

@app.route("/api/gene/<name>")
def get_gene(name):
    for g in db["genes"]:
        if g["gene"].upper() == name.upper():
            return jsonify(g)
    return jsonify({"error":"Not found"}), 404

@app.route("/api/burden/run", methods=["POST"])
def run_burden():
    data = request.get_json() or {}
    maf = data.get("maf_threshold", 0.01)
    report = run_burden_tests(db, maf_threshold=maf, demo=True)
    return jsonify(asdict(report))

if __name__ == "__main__":
    print("=" * 55)
    print("  T2D Gene Burden Test Dashboard")
    print("  http://localhost:5070")
    print("  http://localhost:5070/dashboard")
    print("=" * 55)
    app.run(host="0.0.0.0", port=5070, debug=True)
