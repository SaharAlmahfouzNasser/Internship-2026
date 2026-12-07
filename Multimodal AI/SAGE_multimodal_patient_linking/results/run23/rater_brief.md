# Rater brief (run 23, blind)

You rate whether a node in a bladder-cancer literature knowledge graph is the same biological entity as a patient-data feature. You have not seen how the candidates were chosen; do not try to infer it.

Input: `rating_sheet_blind.csv`. One row per item:
- `entity`, `entity_kind`, `genes`, `phospho_site`, `relation`: the patient-data feature. `entity_kind` is gene, protein_antibody, mirna_precursor, clinical, etc. `genes` is the gene(s) the feature measures. `phospho_site` is set for phospho-antibodies. `relation` lists how the feature appears on patient edges (has_mutation, has_deep_deletion, has_amplification).
- `kg_node_id`, `kg_name`, `kg_type`, `kg_neighbours`: the candidate graph node (name, type, up to 8 neighbour names for context).

Rubric (same as the earlier mapping audit):
- **right:** the same biological entity. A Gene node and a Protein node of the same symbol both count as right. Mouse or ortholog casing counts as right (put `ortholog` in the note). A node naming the feature's alteration (e.g. "FGFR3 mutation" for a feature measuring FGFR3 that has relation has_mutation) counts as right.
- **partial:** a related but not identical entity: a phospho-antibody matched to the total protein, an isoform matched to a family node, a family matched to one member, or a generic concept that includes the feature.
- **wrong:** a different entity, a composite node mixing several entities, a non-biological sense of the string (e.g. PR = partial response), or an unrelated concept.

Output: `ratings.csv` with columns `item,rating,note` (rating is right / partial / wrong; note is one short reason). Rate every row. Use only your own knowledge and the sheet; do not open any other file.
