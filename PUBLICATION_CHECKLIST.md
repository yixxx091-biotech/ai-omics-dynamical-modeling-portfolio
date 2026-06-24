# Publication checklist

Before every public push:

- Confirm that only documentation, diagrams, selected figures, approved
  compact result tables, and intentionally reviewed source code are present.
- Review every public script for hard-coded personal paths, credentials,
  unpublished collaborator information, and dependencies on private data.
- For method capsules, confirm that public code is clearly labeled when it is
  simplified, sanitized, or not checkpoint-compatible with private research
  implementations.
- Confirm that no notebooks, checkpoints, raw data, intermediate data,
  command history, logs, or private design notes are present.
- Search for credentials, personal filesystem paths, private email addresses,
  confidential language, and unpublished collaborator information.
- Review every newly added PDF for document text and metadata.
- Review every CSV for unexpected identifiers or sensitive columns.
- Confirm that smoke-test outputs, caches, and generated demo directories are
  excluded unless they are intentionally reviewed evidence.
- Use a GitHub-provided noreply address for commits.
- Treat anything pushed publicly as permanently disclosed.
