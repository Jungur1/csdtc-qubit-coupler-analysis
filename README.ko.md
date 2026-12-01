[English](./README.md) | **한국어**

# CSDTC 큐비트 커플러 해석 (Ansys 불필요)

[![CI](https://github.com/Jungur1/csdtc-qubit-coupler-analysis/actions/workflows/ci.yml/badge.svg)](https://github.com/Jungur1/csdtc-qubit-coupler-analysis/actions/workflows/ci.yml) [![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](./LICENSE)

2큐비트 + **정전용량 션트 이중 트랜스몬 커플러(CSDTC)** 셀의 잔류 ZZ를 Li et al. 2025([arXiv:2503.03053](https://arxiv.org/abs/2503.03053))
방식으로 재현하는 후처리 코드입니다. HFSS 구동 모달 스윕(조셉슨 접합 5개를 50 Ω 집중 포트로 대체)의 5포트 S 파라미터에서 출발하며,
`numpy`·`scipy`·`matplotlib`만 있으면 됩니다. Ansys도 pyEPR도 라이선스도 필요 없습니다.

```bash
python -m pip install -e ".[test]"
python -m pytest -q                      # 약 10초
python -m csdtc.bbq --out outputs        # 동봉된 셀 5종의 ZZ, outputs/bbq_results.json 생성
python -m csdtc.tolerance --out outputs  # C34 × LJ5 공정 편차 지도 (약 30초)
```

| 셀 | ZZ (kHz) |
| --- | ---: |
| `base` (에어브리지 없음) | −104.3 |
| `bridge2` (채널당 에어브리지 2개) | −45.2 |
| `retuned` | −42.1 |
| `cpw0` (40 µm CPW + TSV, 재조정 전) | −67.7 |
| `cpw_retuned` (제작 가능한 개선안) | **−39.6** |
| 논문 측정값 | −35.4 |

`cpw_retuned`는 C34·LJ5 ±5 % 공정 편차 영역에서 |ZZ| ≤ 50 kHz(−49.1 ~ −30.8 kHz)입니다.
실리콘 두께 350 µm는 논문에 없어 추정한 값이며, 결과는 논문 저자의 수치가 아니라 이 저장소의 재현값입니다.
HFSS 모델 작성 스크립트는 포함하지 않고, 후처리와 필수 S 파라미터 데이터만 담았습니다.

## 기술 보고서 및 후속 4Q 링 교차검증

- **2Q 셀 재현·개선 보고서 (PDF)**: [CSDTC_HFSS_Report_2026.pdf](https://jungur1.github.io/jungur1-portfolio/assets/docs/CSDTC_HFSS_Report_2026.pdf) — 접지 귀환 결합(`C12 < 0`) 규명, 제작 가능 CPW·에어브리지·TSV 개선안(`cpw_retuned`), 공정 편차 지도, 자계·귀환 전류 `−17.1 dB` 비교.
- **4Q 전체 링 EM 교차검증 보고서 (PDF, 10쪽)**: [CSDTC_4Q_CrossVerification_Report_2026.pdf](https://jungur1.github.io/jungur1-portfolio/assets/docs/CSDTC_4Q_CrossVerification_Report_2026.pdf) — `cpw_retuned` 플럭스 의존 5포트 BBQ(ON/OFF `1,395배`) 및 시간 영역 CZ(`99.66%`, `172.4 ns`) 검증, 팀 4Q 링 기준안(`HFSS_4th`) 12모드 가법 드레스드 RSPT2 감사 및 HFSS 6종·Q3D 1종 실측(8개 평면 에어브리지 + 중앙 TSV: 이웃 4변 대기 `|ZZ| = 18.43–35.05 kHz`, 대각 `Q2–Q4 −0.248 kHz` [208배 억제], 4변 CZ `99.45–99.71%`).

MIT License — [LICENSE](./LICENSE) 참고.
