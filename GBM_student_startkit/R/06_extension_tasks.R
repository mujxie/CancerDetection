# Later research tasks, not required for your first week. Discuss the protocol with
# your supervisor before implementing or opening the external test data.

sample_fixed_donors <- function(m,eligible,n,d,seed) {
  # TODO G1: sample n unique reference cells using exactly d distinct donors.
  # Start with donor capacity >= ceiling(n/d) so balanced allocation is feasible.
  # Choose d donors uniformly, allocate floor(n/d) cells to each and one extra
  # cell to n %% d donors. Use only eligible training indices. Return cell IDs.
  # Report infeasible designs explicitly (not a zero score). For a fair comparison,
  # use a COMMON donor eligibility pool for the different d arms where feasible.
  stop('TODO G1: implement fixed-donor sampler')
}

sample_diversity_aware <- function(m,eligible,X,n,seed) {
  # TODO G2: implement a candidate algorithm after the fixed-donor study.
  # Example: one centroid per eligible donor in a training-only gene space;
  # start at the medoid, choose next donor maximizing distance to its nearest
  # selected donor, then allocate cells round-robin (respect capacity).
  # Use only unlabeled/reference training cells whose screening is permitted by
  # the stated budget model; no test expression or test labels.
  # If all eligible cells are available for computing centroids, call this a
  # labeled reference-subset budget, NOT a prospective sequencing-budget experiment.
  # Compare random-cell, uniform-donor, fixed-donor and farthest-first baselines.
  stop('TODO G2: implement after protocol approval')
}

# External cohorts: first write an adapter to return the following standardized
# schema (the Neftel loader has a source-specific state and patient-ID rule).
# X: numeric gene x cell matrix, unique stable gene symbols and cell IDs
# m: data.frame NAME, patient, CellAssignment, state, y, group in X column order
# Add cohort, source cell label, label evidence, assay and sample_id to metadata.
# Do not manufacture AC/MES/NPC/OPC labels if a different study did not publish them.
# For external direct transfer, freeze selected genes, scaling and classifier on
# development data; calculate external probabilities with no model refit.
# A separate within-cohort replication may refit only on that cohort's training donors.
