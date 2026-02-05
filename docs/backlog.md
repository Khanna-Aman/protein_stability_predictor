# Project Backlog

## Future Enhancements

### High Priority
- [ ] Add real FireProtDB dataset integration
- [ ] Implement MMseqs2 clustering for train/test split
- [ ] Add GPU acceleration for XGBoost (if available)
- [ ] Implement proper MSA fetching from UniProt

### Medium Priority
- [ ] Add FoldX energy calculations (requires license)
- [ ] Implement ESM-2 embeddings for sequence features
- [ ] Add ProTherm database as secondary data source
- [ ] Create web interface for predictions

### Low Priority
- [ ] Docker containerization
- [ ] CI/CD pipeline for testing
- [ ] Multi-protein batch processing
- [ ] Integration with AlphaFold2 structures

---

## Known Limitations

| Limitation | Workaround |
|------------|------------|
| No FoldX integration | Uses XGBoost surrogate model |
| Limited to 20 PDBs (demo) | Increase `MAX_PDBS` in config |
| Single protein at a time | Manual iteration |
| CPU-only | Works on laptops, slower than GPU |
| Mock MSA data | Provide real `.fasta` MSA files |

---

## Deferred Features

- **Rosetta integration** - Requires license
- **GROMACS simulations** - Too slow for lite version
- **Cloud deployment** - Out of scope
- **Real-time literature search** - Would need API keys

---

## Technical Debt

- [ ] Add comprehensive unit tests
- [ ] Add type hints to all functions
- [ ] Improve error handling in PDB downloads
- [ ] Add retry logic for network operations
- [ ] Refactor feature factory for better modularity
