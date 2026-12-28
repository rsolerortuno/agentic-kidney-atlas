"""Pydantic v2 contracts of the read-only ccRCC atlas package and its MCP server (no question answering, no traces)."""
from __future__ import annotations

from typing import Any, Literal

from pydantic import BaseModel, ConfigDict, Field


SUPPORTED_SCHEMA_VERSION = "1.0"
VERIFIER_VERSION = "ccrcc_verify_semantic_v1"


class AtlasFileEntry(BaseModel):
    model_config = ConfigDict(extra="forbid")
    filename: str
    sha256: str = Field(min_length=64, max_length=64)
    bytes: int = Field(ge=0)


class AtlasManifest(BaseModel):
    model_config = ConfigDict(extra="forbid")
    atlas_id: str = Field(pattern=r"^[a-z0-9][a-z0-9_-]{0,63}$")
    version: str = Field(min_length=1)
    schema_version: str = SUPPORTED_SCHEMA_VERSION
    title: str
    disease: str
    contrast_label: str = "in disease vs control"
    provenance: str
    license: str
    redistributable: bool = True
    exclusions: list[str] = Field(default_factory=list)
    maintainers: list[str] = Field(default_factory=list)
    language: str = "en"
    report_url: str | None = None
    created_utc: str
    is_synthetic: bool = False
    total_bytes: int = Field(ge=0)
    files: list[AtlasFileEntry] = Field(min_length=1)
    optional_assets: list[AtlasFileEntry] = Field(default_factory=list)


class AtlasRef(BaseModel):
    model_config = ConfigDict(extra="forbid")
    atlas_id: str
    version: str
    schema_version: str
    disease: str = ""
    contrast_label: str = "in disease vs control"
    is_synthetic: bool = False
    redistributable: bool = True
    manifest_sha256: str | None = None


class RetrievedEvidence(BaseModel):
    model_config = ConfigDict(extra="forbid")
    evidence_id: str
    atlas_id: str
    atlas_version: str
    type: str
    source: str
    gene: str | None = None
    date: str | None = None
    excerpt: str
    props: dict[str, Any] = Field(default_factory=dict)


class CitationRef(BaseModel):
    model_config = ConfigDict(extra="forbid")
    evidence_id: str
    atlas_id: str
    atlas_version: str
    source: str
    type: str
    verified_in_package: bool = True
    excerpt: str


class ClaimVerification(BaseModel):
    model_config = ConfigDict(extra="forbid")
    statement: str
    gene: str | None = None
    evidence_ids: list[str] = Field(default_factory=list)
    citations_verified: bool = False
    numbers_checked: bool = False
    direction_checked: bool = False
    interpretation_pending_review: bool = True
    errors: list[str] = Field(default_factory=list)


class DraftClaim(BaseModel):
    """A statement to be checked against the package: the gene it is about, the evidence ids it cites and, optionally, bound numeric claims."""
    model_config = ConfigDict(extra="forbid")
    statement: str = Field(min_length=1, max_length=2000)
    gene: str | None = None
    evidence_ids: list[str] = Field(default_factory=list)
    numeric_claims: list[dict[str, Any]] = Field(default_factory=list)
