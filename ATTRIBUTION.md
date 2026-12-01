# Third-Party Licenses & Attribution

ChemCraft's Rust source code (`mol-graph`, `mol-vector`, `mol-sar`, `mol-admet-bridge`, `mol-synth`, `mol-engine`, `chemcraft-cli`, `chemcraft`) is dual-licensed under **MIT OR Apache-2.0** (see [`LICENSE-MIT`](LICENSE-MIT) and [`LICENSE-APACHE`](LICENSE-APACHE)).

ChemCraft is a clean-room implementation of public cheminformatics algorithms and does **not** incorporate or link proprietary code from ChemDraw, RDKit, DataWarrior, OpenEye, or Schrödinger.

---

## Core Rust & Desktop UI Dependencies

| Component | Purpose | License | Upstream |
|---|---|---|---|
| **`craftbio-libs`** (`craftbio-sandbox`, `craftbio-scene`, `craftbio-report`, `craftbio-ui`) | Shared CraftBio sandboxing, Craft Link v1 IPC, XSS-safe reporting, and desktop UI chrome | MIT OR Apache-2.0 | https://github.com/acs-foundry/craftbio-libs |
| **`storytold/craft-libs`** & **`storytold/egui`** (`egui`, `eframe`, `epaint`) | Desktop UI framework, dialogs, settings, and Craft Link IPC | MIT OR Apache-2.0 | https://github.com/storytold/craft-libs |
| **`epaint_default_fonts`** | Default desktop UI typography (Hack / Ubuntu / Emoji fonts) | **OFL-1.1** AND **Ubuntu-font-1.0** | https://github.com/emilk/egui |
| **`icu_*` / `unicode-*`** | Unicode normalization and text segmentation | **Unicode-3.0** | https://github.com/unicode-org/icu4x |
| **`tiny-skia`**, **`png`**, **`flate2`**, **`rayon`**, **`serde`** | 2D vector rasterization, PNG encoding, compression, parallelism, serialization | BSD-3-Clause / MIT / Apache-2.0 | https://crates.io |

---

## Public Scientific Algorithms & Literature References

- **Topological Polar Surface Area (TPSA):** Ertl, P., Rohde, B., & Selzer, P. *J. Med. Chem.* 2000, 43(20), 3714–3717.
- **Atomic LogP / Molar Refractivity:** Wildman, S. A., & Crippen, G. M. *J. Chem. Inf. Comput. Sci.* 1999, 39(5), 868–873.
- **QED Drug-Likeness:** Bickerton, G. R., et al. *Nat. Chem.* 2012, 4, 90–98.
- **PAINS Substructure Filters:** Baell, J. B., & Holloway, G. A. *J. Med. Chem.* 2010, 53(7), 2719–2740.
- **Retro\* Retrosynthesis Search:** Chen, B., et al. *ICML* 2020.

*Trademarks (ChemDraw, DataWarrior, RDKit, UCSF ChimeraX, PyMOL, Schrödinger) belong to their respective owners and are referenced solely for interoperability or comparison.*
