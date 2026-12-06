"""Stage 1, ingest: read literature reaction files into one common record format."""

# The sources whose records may become positives. Chemlex has an adapter too, but it is a
# benchmark: its conversions are outcomes and never enter training (CLAUDE.md §6, ADR 061).
LITERATURE_SOURCES = frozenset(
    {"orderly", "uspto_grants", "uspto_applications", "choriso", "pistachio"}
)
