# Changed

## English

- `simcase.studio`: **`measured.reuse` lists meshes, solves and transfers only (CAD stage 7d-2 section 5).** A run no longer adds a `factorization` stage, recomputed as `not_kept` or `disabled`, for each part that factored a system. In this stage no reuse entry has the stage `factorization` or `geometry`. A factorization is still made again by every run that solves (Q3). See [stage 7d-2](docs/packages/simcase/cad_stage7d2.md).

## 한국어

- `simcase.studio`: **`measured.reuse`는 메시, 풀이, 전달만 적습니다(CAD 7d-2단계 5절).** 실행은 더 이상 계를 분해한 부분마다 `factorization` 단계(`not_kept` 또는 `disabled`)를 덧붙이지 않습니다. 이 단계에서는 어떤 재사용 항목도 `factorization`이나 `geometry` 단계를 갖지 않습니다. 분해는 여전히 풀이하는 실행마다 새로 합니다(Q3). [7d-2단계](packages/simcase/cad_stage7d2.md)를 보세요.
