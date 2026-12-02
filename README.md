# Solar_multiwb-big-data_analysis

Analysis codes for multi-wavelength solar event studies built on the
[Solar_data_mining](https://github.com/atul3790/Solar_data_mining) download and preparation modules (the base kit: acquisition, overlays, PFSS — set it on `PYTHONPATH` before using anything below).

Each sub-project lives in its own folder on `main`, not on a separate branch. A sub-project is developed on a short-lived feature branch, then merged into `main` under its own folder once it's in a working state.

| Folder | Contents |
|---|---|
| [`Dynamic_structure_tracking/`](Dynamic_structure_tracking) | CME and dynamic-structure tracking flow movies (LASCO C2/C3, STEREO COR1/COR2, COR2+HI1 and Solar Orbiter Metis); PFSS/light-curve overlay frames (LASCO, STEREO, PSP/WISPR); coronagraph + EUV overlay frames with a STIX + GOES panel (Metis + EUI, LASCO + AIA, COR2 + EUVI) |

See the README inside each folder for installation and usage. When a sub-project is ready to accompany a paper, it's extracted into its own standalone public repo via `git subtree split -P <folder> -b <folder>_publish` rather than published from here directly — this repo can stay private with every sub-project's work-in-progress folders together.

# Contributors

- Atul Mohan — project lead, coding, implementation, and analysis
- ChatGPT (GPT-5) — AI-coding assistant
- Claude (Anthropic) — AI-assisted troubleshooting, GitHub repository handling, and documentation
