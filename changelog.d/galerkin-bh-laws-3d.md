# Changed

## English

- `galerkin`: **internal only:** the package-private `_bh_laws` keeps the law each `FrohlichBH` and `BHCurve` registers when it is built (and when it is copied or unpickled), and the 2D and 3D nonlinear magnetostatic solves take the laws from it, bound to the curves' public attributes as before. The 3D solve no longer reads a curve's private methods. Results are unchanged. [Architecture](docs/architecture.md#inside-galerkin-core-physics-and-coupling).

## 한국어

- `galerkin`: **내부 정리만:** 패키지 비공개 `_bh_laws`가 각 `FrohlichBH`와 `BHCurve`가 생성될 때(그리고 복사되거나 unpickle될 때) 등록하는 법칙을 보관하고, 2D와 3D 비선형 정자기 풀이가 이것을 전과 같이 곡선의 공개 속성에 묶어 받습니다. 3D 풀이는 더 이상 곡선의 비공개 메서드를 읽지 않습니다. 결과는 바뀌지 않았습니다. [아키텍처](architecture.md#galerkin-안-core-physics-coupling).
