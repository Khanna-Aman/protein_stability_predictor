# src/engines/engine_a/knowledge_base.py
"""
ChromaDB-based knowledge base for literature storage and retrieval.
All operations are free (no paid APIs).
"""

import os
import logging
from typing import List, Dict, Optional

import chromadb
from chromadb.config import Settings

import sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))))
from config_lite import CONFIG

# Configure logging
logging.basicConfig(level=logging.INFO, format='%(asctime)s - %(levelname)s - %(message)s')
logger = logging.getLogger(__name__)


class LiteratureKnowledgeBase:
    """
    ChromaDB-based vector store for protein literature.
    Uses local persistence and free sentence-transformers for embeddings.
    """
    
    COLLECTION_NAME = "protein_stability_literature"
    
    def __init__(self, persist_dir: str = None):
        """
        Args:
            persist_dir: Directory for ChromaDB persistence
        """
        self.persist_dir = persist_dir or CONFIG.CHROMA_DB_DIR
        
        # Initialize ChromaDB with local persistence
        self.client = chromadb.PersistentClient(
            path=self.persist_dir,
            settings=Settings(anonymized_telemetry=False)
        )
        
        # Get or create collection
        self.collection = self._get_or_create_collection()
        
        logger.info(f"Knowledge base initialized with {self.collection.count()} documents")
    
    def _get_or_create_collection(self):
        """Gets existing collection or creates new one."""
        try:
            return self.client.get_or_create_collection(
                name=self.COLLECTION_NAME,
                metadata={"description": "Protein stability literature for RAG"}
            )
        except Exception as e:
            logger.error(f"Failed to create collection: {e}")
            raise
    
    def add_documents(self, documents: List[str], metadatas: List[Dict] = None, 
                      ids: List[str] = None) -> int:
        """
        Adds documents to the knowledge base.
        
        Args:
            documents: List of text documents
            metadatas: Optional metadata for each document
            ids: Optional unique IDs for each document
            
        Returns:
            int: Number of documents added
        """
        if not documents:
            return 0
        
        # Limit for memory
        if len(documents) > CONFIG.MAX_RAG_DOCUMENTS:
            logger.warning(f"Limiting documents from {len(documents)} to {CONFIG.MAX_RAG_DOCUMENTS}")
            documents = documents[:CONFIG.MAX_RAG_DOCUMENTS]
            if metadatas:
                metadatas = metadatas[:CONFIG.MAX_RAG_DOCUMENTS]
        
        # Generate IDs if not provided
        if ids is None:
            existing_count = self.collection.count()
            ids = [f"doc_{existing_count + i}" for i in range(len(documents))]
        
        # Generate default metadata if not provided
        if metadatas is None:
            metadatas = [{"source": "unknown"} for _ in documents]
        
        try:
            self.collection.add(
                documents=documents,
                metadatas=metadatas,
                ids=ids
            )
            logger.info(f"Added {len(documents)} documents to knowledge base")
            return len(documents)
        except Exception as e:
            logger.error(f"Failed to add documents: {e}")
            return 0
    
    def query(self, query_text: str, n_results: int = None) -> List[Dict]:
        """
        Queries the knowledge base for relevant documents.
        
        Args:
            query_text: Query string
            n_results: Number of results to return
            
        Returns:
            List of result dictionaries with 'document', 'metadata', 'distance'
        """
        n_results = n_results or CONFIG.RAG_TOP_K
        
        if self.collection.count() == 0:
            logger.warning("Knowledge base is empty, no results to return")
            return []
        
        try:
            results = self.collection.query(
                query_texts=[query_text],
                n_results=min(n_results, self.collection.count())
            )
            
            # Format results
            formatted = []
            if results['documents'] and results['documents'][0]:
                for i, doc in enumerate(results['documents'][0]):
                    formatted.append({
                        'document': doc,
                        'metadata': results['metadatas'][0][i] if results['metadatas'] else {},
                        'distance': results['distances'][0][i] if results['distances'] else 0.0
                    })
            
            return formatted
            
        except Exception as e:
            logger.error(f"Query failed: {e}")
            return []
    
    def add_sample_data(self):
        """
        Adds sample protein stability literature for demo purposes.
        This is synthetic data for testing the RAG pipeline.
        """
        sample_docs = [
            "Mutation of Ser57 to Ala in lipase increases thermostability by 5°C through removal of hydrogen bond donor.",
            "Introducing proline at position 42 in alpha-helix regions destabilizes the protein fold.",
            "Glycine to Alanine substitutions at flexible loop regions can reduce conformational entropy and increase stability.",
            "Disulfide bridge introduction between Cys23 and Cys87 significantly stabilizes the tertiary structure.",
            "Salt bridge formation between Glu45 and Lys102 contributes 2 kcal/mol to protein stability.",
            "Buried hydrophobic residues like Ile, Leu, Val at position 67 enhance core packing.",
            "Surface exposed polar residues at position 134 tolerate most substitutions without stability loss.",
            "Mutation A45V in lipase A shows improved thermal stability with ddG of -1.2 kcal/mol.",
            "The L156I mutation demonstrates enhanced packing in the hydrophobic core region.",
            "Replacing Met with Leu at position 120 removes oxidation-sensitive residue while maintaining stability.",
        ]
        
        metadatas = [
            {"source": "synthetic_demo", "protein": "lipase", "type": "thermostability"},
            {"source": "synthetic_demo", "protein": "general", "type": "destabilizing"},
            {"source": "synthetic_demo", "protein": "general", "type": "stabilizing"},
            {"source": "synthetic_demo", "protein": "general", "type": "disulfide"},
            {"source": "synthetic_demo", "protein": "general", "type": "salt_bridge"},
            {"source": "synthetic_demo", "protein": "general", "type": "hydrophobic"},
            {"source": "synthetic_demo", "protein": "general", "type": "surface"},
            {"source": "synthetic_demo", "protein": "lipase", "type": "beneficial"},
            {"source": "synthetic_demo", "protein": "general", "type": "packing"},
            {"source": "synthetic_demo", "protein": "general", "type": "oxidation"},
        ]
        
        return self.add_documents(sample_docs, metadatas)
    
    def clear(self):
        """Clears all documents from the collection."""
        try:
            self.client.delete_collection(self.COLLECTION_NAME)
            self.collection = self._get_or_create_collection()
            logger.info("Knowledge base cleared")
        except Exception as e:
            logger.error(f"Failed to clear knowledge base: {e}")
