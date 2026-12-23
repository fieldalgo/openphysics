# Fixed

## English

- `simcase`, `galerkin`: **`mechanics.prestressed_harmonic3d` and `galerkin.prestressed_harmonic3d.solve_prestressed_harmonic_3d` warn of a slender body on too few linear tetrahedra.** Such a body is too stiff and its resonances move: the shipped example at `element_order` 1 answers 3.38e-6 m at 1300 Hz instead of 6.93e-5 m, and nothing said so. The document gives `W-P1-LOCKING`, or `W-P2-THIN-PLATE` at order 2, as the prestressed modes do; `accept` acknowledges it and `--strict` exits 3 without that. No result changes. [Harmonic response under static loads](docs/packages/simcase/mechanics_prestressed_harmonic3d.md).

## 한국어

- `simcase`, `galerkin`: **`mechanics.prestressed_harmonic3d`와 `galerkin.prestressed_harmonic3d.solve_prestressed_harmonic_3d`가 가는 물체를 너무 적은 선형 사면체로 풀면 경고합니다.** 그런 물체는 너무 뻣뻣해져 공진이 자리를 옮깁니다. 배포 예제를 `element_order` 1로 풀면 1300 Hz의 진폭이 6.93e-5 m가 아니라 3.38e-6 m인데 아무 말도 없었습니다. 이제 문서는 예응력 모드와 같이 `W-P1-LOCKING`을, 차수 2에서는 `W-P2-THIN-PLATE`를 냅니다. `accept`로 인정할 수 있고, 인정하지 않으면 `--strict`가 종료 코드 3으로 끝납니다. 결과는 바뀌지 않습니다. [정적 하중 아래의 조화 응답](packages/simcase/mechanics_prestressed_harmonic3d.md).
