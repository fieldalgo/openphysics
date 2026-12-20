# Added

## English

- `simcase`: **Example `em_driven3d_dielectric_slab`.** A 20 mm × 10 mm guide, 40 mm long, with a full cross-section lossy slab (ε_r = 2.2 + 0.02i) between two TE10 ports at 10 GHz, element order 2 (`python -m simcase example em_driven3d_dielectric_slab`). Tests check it against TE10 closed forms written in the test: the empty guide within 2e-3, the lossless slab within 2.4e-4 at 2.5 mm elements (2.4e-3 at 5 mm), and the lost power fraction 0.0328 of each port against the closed form's 0.03277; S is reciprocal within round-off. [em.driven3d](docs/packages/simcase/em_driven3d.md).

## 한국어

- `simcase`: **예제 `em_driven3d_dielectric_slab`.** 길이 40 mm, 단면 20 mm × 10 mm 도파관이며, 10 GHz의 두 TE10 포트 사이에 단면 전체를 채운 손실 판(ε_r = 2.2 + 0.02i)이 있고 요소 차수는 2입니다(`python -m simcase example em_driven3d_dielectric_slab`). 시험이 시험 안에 쓴 TE10 닫힌 꼴과 비교합니다. 빈 도파관은 2e-3 안, 손실 없는 판은 2.5 mm 요소에서 2.4e-4 안(5 mm에서 2.4e-3), 각 포트의 손실 전력 비율 0.0328은 닫힌 꼴의 0.03277과 같습니다. S는 반올림 오차 안에서 상반적입니다. [em.driven3d](packages/simcase/em_driven3d.md).
