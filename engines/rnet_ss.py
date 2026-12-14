#!/usr/bin/env python3
"""Pair logits of RibonanzaNet-SS, the model behind Eterna's `RibonanzaNet-SS` folding engine.

  rnet_ss.py RIBONANZANET_DIR RibonanzaNet-SS.pt < sequences > logits.jsonl

RIBONANZANET_DIR is a clone of github.com/Shujun-He/RibonanzaNet. Reads ACGU sequences (one per
line) and writes one JSON line per sequence: row y holds the logits of pairs (y, x) for x = y..n-1.
The model class and the tokens are those of EternaJS lib/RibonanzaNet/export_onnx.py, which
exports the same network to the ONNX file the game runs. Needs torch, einops, pyyaml, matplotlib
(RibonanzaNet's Network.py imports it). ../check_design.py turns the logits into a structure.
"""
import contextlib, json, sys
from pathlib import Path

import torch
import yaml

repo, weights = sys.argv[1:3]
sys.path.insert(0, repo)
from Network import RibonanzaNet


class Config:
    def __init__(self, **entries):
        self.__dict__.update(entries)


class FinetunedRibonanzaNet(RibonanzaNet):
    def __init__(self, config):
        config.dropout = 0.3
        super().__init__(config)
        self.dropout = torch.nn.Dropout(0.0)
        self.ct_predictor = torch.nn.Linear(64, 1)

    def forward(self, src):
        B, L = src.shape
        mask = torch.ones_like(src).long()
        src = self.encoder(src).reshape(B, L, -1)
        pairwise = self.outer_product_mean(src) + self.pos_encoder(src)
        for layer in self.transformer_encoder:
            src, pairwise = layer(src, pairwise, mask, return_aw=False)
        pairwise = pairwise + pairwise.permute(0, 2, 1, 3)
        return self.ct_predictor(self.dropout(pairwise)).squeeze(-1)


seqs = sys.stdin.read().split()                           # all of it first, so the pipes cannot deadlock
with contextlib.redirect_stdout(None):                    # Network.py prints while it builds the model
    model = FinetunedRibonanzaNet(Config(**yaml.safe_load(Path(repo, 'configs/pairwise.yaml').read_text())))
model.load_state_dict(torch.load(weights, map_location='cpu'))
model.eval()
with torch.no_grad():
    for seq in seqs:
        out = model(torch.tensor(['ACGU'.index(b) for b in seq]).unsqueeze(0))[0]
        print(json.dumps([out[y, y:].tolist() for y in range(len(seq))]), flush=True)
