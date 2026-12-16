# 7.3 waveform-preserving experiment

The 7.2 perceptual feedback did not match its numeric improvement. Compare different synthesis architectures before changing the main UI.

- Verhelst & Roelands (1993), WSOLA, DOI: 10.1109/ICASSP.1993.319366; https://www.isca-archive.org/eurospeech_1993/roelands93_eurospeech.html . The paper is about speech; our pitch-aware grain search and fixed onset/release map are a new experimental adaptation.
- Serra & Smith (1990), SMS, https://mtg.upf.edu/node/251 . Our complementary STFT mask is not a faithful SMS implementation. We retain a recording-derived residual instead of generating a noise proxy.
- Three candidates: pitch-shifted recording + waveform similarity OLA, recording attack + additive sustain, recording attack + harmonic sustain + recorded residual. Training notes are distinct from validation/test notes. A/B RMS matched. 7.1 and 7.2 regenerated for the same targets.
- The second harmonic edit is a proof of concept for phase-preserving harmonic editing, not yet a full interactive editor. Metrics are unchanged from 7.2. No professional sound labels or auditory assessment. Candidate selection is based on validation only; independent test results are reported without selection.
