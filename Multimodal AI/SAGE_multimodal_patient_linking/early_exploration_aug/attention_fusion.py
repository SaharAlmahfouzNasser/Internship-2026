"""Mask-aware additive-attention fusion module -- correctness smoke test.

Four modality slots (matching Task 3's fused-embedding structure):
  clinical_text : GatorTron CLS embedding, 1024-dim
  wsi_uni       : UNI embedding, 1024-dim
  wsi_uni2h     : UNI2-h embedding, 1536-dim
  molecular     : SeNMo embedding, 48-dim

Scoring: small additive-attention MLP, one modality-specific linear layer
per modality projecting to a shared hidden dim, tanh, then a shared vector
to a scalar score. The modality mask is applied by setting masked scores to
-inf BEFORE softmax, so masked modalities get exactly 0.0 weight by
construction (not something the network has to learn).

Two combination modes:
  weighted_sum    -- each modality projected to a common aligned dim, then
                      summed with its attention weight (needs equal dims).
  weighted_concat -- each modality's raw slice scaled by its attention
                      weight, then concatenated (no dimension alignment).
"""
import torch
import torch.nn as nn

MODALITY_DIMS = {
    "clinical_text": 1024,
    "wsi_uni": 1024,
    "wsi_uni2h": 1536,
    "molecular": 48,
}
MODALITIES = list(MODALITY_DIMS.keys())


class ModalityAttentionFusion(nn.Module):
    def __init__(self, modality_dims=MODALITY_DIMS, score_hidden=64, aligned_dim=256):
        super().__init__()
        self.modality_dims = modality_dims
        self.modalities = list(modality_dims.keys())

        # Additive-attention scoring: per-modality projection to a shared
        # hidden size, then a shared vector to a scalar score.
        self.score_proj = nn.ModuleDict({
            m: nn.Linear(d, score_hidden) for m, d in modality_dims.items()
        })
        self.score_v = nn.Linear(score_hidden, 1, bias=False)

        # Per-modality alignment heads, only used for weighted_sum.
        self.align_proj = nn.ModuleDict({
            m: nn.Linear(d, aligned_dim) for m, d in modality_dims.items()
        })
        self.aligned_dim = aligned_dim

    def compute_weights(self, embeddings: dict, mask: dict):
        """embeddings: {modality: (batch, dim)} tensors (zeros where masked
        is fine -- the mask param is what actually enforces zero weight).
        mask: {modality: (batch,) bool tensor}, True = present.
        Returns: weights dict {modality: (batch,) tensor}, softmax'd across
        present modalities only.
        """
        batch = next(iter(embeddings.values())).shape[0]
        scores = []
        for m in self.modalities:
            h = torch.tanh(self.score_proj[m](embeddings[m]))
            s = self.score_v(h).squeeze(-1)  # (batch,)
            scores.append(s)
        scores = torch.stack(scores, dim=1)  # (batch, n_modalities)

        mask_tensor = torch.stack([mask[m].float() for m in self.modalities], dim=1)  # (batch, n_modalities)
        # Mask BEFORE softmax: masked slots -> -inf so softmax forces them to exactly 0.
        masked_scores = scores.masked_fill(mask_tensor == 0, float("-inf"))
        weights = torch.softmax(masked_scores, dim=1)  # (batch, n_modalities)

        return {m: weights[:, i] for i, m in enumerate(self.modalities)}

    def forward(self, embeddings: dict, mask: dict, mode: str):
        weights = self.compute_weights(embeddings, mask)

        if mode == "weighted_sum":
            aligned = {m: self.align_proj[m](embeddings[m]) for m in self.modalities}
            fused = sum(weights[m].unsqueeze(-1) * aligned[m] for m in self.modalities)
        elif mode == "weighted_concat":
            scaled = [weights[m].unsqueeze(-1) * embeddings[m] for m in self.modalities]
            fused = torch.cat(scaled, dim=-1)
        else:
            raise ValueError(f"Unknown mode: {mode}")

        return fused, weights
