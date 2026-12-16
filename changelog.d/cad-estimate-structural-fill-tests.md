# Changed

## English

- `simcase.studio`: **the advisory-memory test of the structural direct term expects the stage 7d fill.** `test_the_structural_term_before_meshing_bounds_the_path` now computes the direct term with F = max(1.62 n^1.65, 0.94 n^1.733, 0.49 n^1.789) (CAD document version 12 section 15) instead of 1.62 n^1.65. Its other assertions are unchanged: direct at or below 10,000 free unknowns, the larger of direct and conjugate gradients above, and conjugate gradients leading at 10,200. See [the CAD support page](docs/packages/simcase/cad_support.md#runs-and-their-limits).

## 한국어

- `simcase.studio`: **구조 직접 경로 항의 조언용 메모리 시험이 7d단계 채움을 기대합니다.** `test_the_structural_term_before_meshing_bounds_the_path`는 이제 직접 경로 항을 1.62 n^1.65 대신 F = max(1.62 n^1.65, 0.94 n^1.733, 0.49 n^1.789)(CAD 문서 버전 12 15절)로 계산합니다. 다른 단언은 그대로입니다. 자유 미지수 10,000개 이하에서는 직접 경로, 그 위에서는 직접 경로와 켤레 기울기 중 큰 값이며, 10,200개에서는 켤레 기울기가 앞섭니다. [CAD 지원 범위](packages/simcase/cad_support.md#실행과-한도)를 보세요.
