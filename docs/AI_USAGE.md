# AI Usage in MoleditPy Development

This document records the generative AI tools and models used while developing MoleditPy and its official plugins, and the scope of that use. It is the authoritative list.

For exact per-change attribution, refer to the commit history (`Assisted-by` / `Co-Authored-By` trailers) in each repository.

The author manually reviewed and verified all AI-generated code and documents, and retains full intellectual responsibility for the software's architecture, security, and scientific accuracy.

---

## Scope of Use

AI assistance was applied to:

- Code generation and refactoring
- Test authoring
- Bug investigation and security review
- Documentation drafting

Every change was reviewed by the author before being committed. Design decisions, the plugin API contract, and all scientific claims are the author's own.

---

## Tools

| Tool | Versions |
|---|---|
| Anthropic Claude Code | 2.1.89–2.1.268 |
| GitHub Copilot (via Visual Studio Code) | 1.107–1.110 |
| Google Antigravity | 1.13–1.21, 2.0–2.40 |
| OpenAI Codex | 0.118–0.151 |

---

## Models

| Vendor | Models |
|---|---|
| Anthropic | Claude Sonnet 4.5, Claude Sonnet 4.6, Claude Sonnet 5, Claude Sonnet 5.5, Claude Sonnet 5.6, Claude Opus 4.5, Claude Opus 4.6, Claude Opus 4.8, Claude Opus 5, Claude Opus 5.5, Claude Opus 5.6, Claude Haiku 4.5, Claude Fable 5, Claude Fable 5.2, Claude Mythos 5.1, Claude Mythos 5.2 |
| Google | Gemini 3 Pro, Gemini 3 Flash, Gemini 3.1 Pro, Gemini 3.1 Flash, Gemini 3.5 Flash, Gemini 3.7 Flash, Gemini 3.8 Flash, Gemini 4 Carbon, Gemini 4 Helium, Gemini 4 Hydrogen, Gemini 4 Neon |
| Meta | Muse Spark 1.3 |
| OpenAI | GPT-4o, GPT-4.1, GPT-5, GPT-5.1-Codex-Mini, GPT-5.2-Codex, GPT-5.3-Codex, GPT-5.4, GPT-5.4-Mini, GPT-5.5, GPT-5.6 Luna, GPT-5.6 Terra, GPT-6 Luna, GPT-6 Astra, GPT-6.1 Sol |

---

## Maintenance

Add new tools and models here as they are used.

_Last updated: 2026-12-26._
