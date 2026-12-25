# Changed

## English

- `simcase` Studio: **the estimated time of a study that solves once on one mesh is taken at 1.2 times the counted tetrahedra, not 1.86.** On 30 public parts every first-order run took less than that, at most 0.86 of the time for the count itself; the estimate is now about a third shorter. Coupled loops and runs on several meshes keep 1.86. The estimate route names the factor in `time_margin`. [CAD document version 16 section 21.2](docs/packages/simcase/cad_document_v16.md#212-the-count-before-meshing).

## 한국어

- `simcase` Studio: **한 메시에서 한 번 푸는 스터디의 예상 시간을 센 사면체의 1.86배가 아니라 1.2배로 잡습니다.** 공개 부품 30개의 1차 실행은 모두 이보다 적게 걸렸고, 센 수 그대로의 시간에 견줘도 많아야 0.86배였습니다. 예상 시간은 전보다 약 3분의 1 짧아집니다. 결합 반복과 여러 메시의 실행은 1.86을 그대로 씁니다. 추정 경로는 이 배수를 `time_margin`으로 알립니다. [CAD 문서 버전 16의 21.2절](packages/simcase/cad_document_v16.md#212-메시-전의-셈).