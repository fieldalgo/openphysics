# Added

## English

- Experimental: `galerkin.laminate_crack_band` follows a laminated shell or flat plate through damage beyond its ultimate load. You give a fracture energy for each failure mode, so the calculated load depends far less on the element size than with ply discount. For [90/0/±45]3s coupons with a hole it is within 10 % of tests at 2 mm but 16 to 29 % too high at 6 and 10 mm; the page lists every criterion that is not met. [Usage and validation](docs/packages/galerkin/laminate_crack_band.md).

## 한국어

- 실험 단계: `galerkin.laminate_crack_band`로 적층 쉘과 평판이 손상을 입어 최종 하중을 넘어서는 과정을 따라갈 수 있습니다. 파손 모드마다 파괴 에너지를 직접 주므로, 층 강성 저감보다 계산 하중이 요소 크기에 훨씬 덜 의존합니다. 구멍 뚫린 [90/0/±45]3s 시편에서 2 mm 구멍은 시험과 10 % 이내로 맞지만 6 mm와 10 mm 구멍은 16~29 % 높게 나옵니다. 충족하지 못한 기준은 모두 문서에 적었습니다. [사용법과 검증](packages/galerkin/laminate_crack_band.md).
