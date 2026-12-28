"""Read-only ccRCC atlas package manager, explorer, verifier and MCP server (`ccrcc-atlas`). Independent of the colitis repository."""
from __future__ import annotations

from typing import Any

from .contracts import AtlasManifest, AtlasRef, CitationRef, ClaimVerification, DraftClaim, RetrievedEvidence
from .packages import PackageError, PackageManager, atlas_home, build_demo_package, export_ccrcc_package, export_kg_package
from .store import ReadOnlyAtlasStore
from .verification import verify_claims_against_store

__all__ = ["AtlasManifest", "AtlasRef", "CitationRef", "ClaimVerification", "DraftClaim", "RetrievedEvidence", "PackageError", "PackageManager",
           "ReadOnlyAtlasStore", "atlas_home", "build_demo_package", "export_ccrcc_package", "export_kg_package", "verify_claims_against_store",
           "build_mcp_server", "render_mcp_config", "AtlasMCPService"]


def __getattr__(name: str) -> Any:
    """Load FastMCP only when the server is asked for, so the package manager starts fast."""
    if name in ("AtlasMCPService", "build_mcp_server", "render_mcp_config"):
        from . import mcp_server
        return getattr(mcp_server, name)
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
