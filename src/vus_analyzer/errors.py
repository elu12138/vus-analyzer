"""Domain errors with messages suitable for both CLI and web users."""

from __future__ import annotations


class VusAnalyzerError(Exception):
    """Base class for expected, user-actionable failures."""


class VariantInputError(VusAnalyzerError, ValueError):
    """An input variant cannot be parsed or is internally inconsistent."""


class VariantResolutionError(VusAnalyzerError):
    """An identifier could not be resolved to one canonical missense variant."""


class AmbiguousVariantError(VariantResolutionError):
    """An identifier maps to more than one canonical protein change."""

    def __init__(self, message: str, candidates: list[str] | None = None):
        super().__init__(message)
        self.candidates = candidates or []


class RetrievalError(VusAnalyzerError):
    """A public annotation service failed or returned an unusable payload."""


class TransientRetrievalError(RetrievalError):
    """A retryable upstream failure (timeout, 429, or 5xx)."""


class MappingError(VusAnalyzerError):
    """A structure could not be mapped to the canonical residue."""


class WildTypeMismatchError(MappingError):
    """The canonical sequence and the structure disagree at the target site."""


class StructureFetchError(VusAnalyzerError):
    """A structure or its companion PAE file could not be obtained."""


class MutagenesisError(VusAnalyzerError):
    """A mutant coordinate model could not be produced or validated."""


class OptionalDependencyError(VusAnalyzerError):
    """An optional scientific dependency is missing or unusable."""

