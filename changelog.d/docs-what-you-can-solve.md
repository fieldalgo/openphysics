# Added

## English

- **What OpenPhysics can solve.** A [capability table](docs/capabilities.md) with one row per physics and dimension: the galerkin engine modules, the simcase document types, whether Studio runs them, the time behaviour, the linearity and the page with the validation. `tools/capability_table.py --check`, run in CI, fails when a registered document type, a public galerkin module or a Studio run table is missing from it or a validation link breaks, and names the line to change. The README's "What you can solve" and "Current limits" now summarize the table and state what works well and what is weak or missing compared with commercial tools, each with a link. [The first 15 minutes](docs/getting-started/first-15-minutes.md) installs from the repository, runs a heat model from the command line and in Studio, and changes a value.

## 한국어

- **OpenPhysics로 풀 수 있는 문제.** 물리와 차원마다 한 행인 [기능 표](capabilities.md): galerkin 엔진 모듈, simcase 문서 유형, Studio 실행 여부, 시간 거동, 선형성, 검증 문서. CI에서 실행하는 `tools/capability_table.py --check`는 등록된 문서 유형, galerkin 공개 모듈이나 Studio 실행 표가 빠지거나 검증 링크가 깨지면 실패하고 고칠 줄을 밝힙니다. README의 "What you can solve"와 "Current limits"는 이제 표를 요약하고, 상용 도구와 비교해 잘 되는 것과 약하거나 없는 것을 링크와 함께 적습니다. [처음 15분](getting-started/first-15-minutes.md)은 저장소에서 설치하고 열전도 모델을 명령줄과 Studio에서 실행하고 값을 바꿉니다.
