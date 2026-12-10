"""Stage 1, ingest: read literature reaction files into one common record format."""

# The sources whose records may become positives.
LITERATURE_SOURCES = frozenset(
    {
        "orderly",
        "uspto_grants",
        "uspto_applications",
        "choriso",
        "pistachio",
        "journals",
    }
)
