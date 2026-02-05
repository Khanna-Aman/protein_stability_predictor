# src/engines/engine_a/models.py
"""
Data models for Engine A (Literature RAG).
"""

from dataclasses import dataclass
from typing import List, Optional


@dataclass
class MutationSeed:
    """Represents a mutation suggestion from literature."""
    
    position: int
    wild_type: str
    mutation: str
    source: str  # Source paper/document
    confidence: float  # 0-1 confidence score
    context: str  # Surrounding text context
    mapped_position: Optional[int] = None  # Position after homology mapping


@dataclass
class LiteratureChunk:
    """A chunk of literature text for RAG."""
    
    text: str
    source: str
    metadata: dict


@dataclass
class AlignmentResult:
    """Result of sequence alignment for homology mapping."""
    
    query_pos: int
    target_pos: int
    score: float
    identity: float
