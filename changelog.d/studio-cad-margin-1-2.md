# Changed

## English

- `simcase` Studio: **the estimated time of a study that solves once on one mesh is taken at 1.2 times the counted tetrahedra, not 1.86.** On 30 public parts every first-order run took less than that, at most 0.86 of the time for the count itself; the estimate is now about a third shorter. Coupled loops and runs on several meshes keep 1.86. The estimate route names the factor in `time_margin`. [CAD document version 16 section 21.2](docs/packages/simcase/cad_document_v16.md#212-the-count-before-meshing).
- `simcase` Studio: **a first-order structure within the element limit is no longer refused before meshing for its memory.** Its memory, alone or after its heat, is also taken at 1.2 times the count (`memory_margin`), so that at the default 8,192 MB the memory would refuse from about 740,000 counted tetrahedra (477,000 before), past the element limit of 600,000. Five runs on NIST parts that were refused now finish, with 1.4 to 4.8 GB. A run that passes the memory limit while it solves is stopped and says so, as before. Coupled loops, second-order structures, heat and electric runs are unchanged. [Section 21.2](docs/packages/simcase/cad_document_v16.md#212-the-count-before-meshing).

## 한국어

- `simcase` Studio: **한 메시에서 한 번 푸는 스터디의 예상 시간을 센 사면체의 1.86배가 아니라 1.2배로 잡습니다.** 공개 부품 30개의 1차 실행은 모두 이보다 적게 걸렸고, 센 수 그대로의 시간에 견줘도 많아야 0.86배였습니다. 예상 시간은 전보다 약 3분의 1 짧아집니다. 결합 반복과 여러 메시의 실행은 1.86을 그대로 씁니다. 추정 경로는 이 배수를 `time_margin`으로 알립니다. [CAD 문서 버전 16의 21.2절](packages/simcase/cad_document_v16.md#212-메시-전의-셈).
- `simcase` Studio: **요소 한도 안의 1차 구조를 메모리 때문에 메시 전에 거부하지 않습니다.** 단독이든 열 다음이든 그 메모리도 센 수의 1.2배로 잡아(`memory_margin`), 기본 8,192 MB에서 메모리가 거부하는 것은 센 사면체 약 740,000개부터이며(전에는 477,000개) 요소 한도 600,000개보다 큽니다. 거부되던 NIST 부품의 실행 다섯이 이제 1.4~4.8 GB로 끝납니다. 풀이 중에 메모리 한도를 넘은 실행은 전처럼 멈추고 그렇다고 말합니다. 결합 반복, 2차 구조, 열과 전기 실행은 그대로입니다. [21.2절](packages/simcase/cad_document_v16.md#212-메시-전의-셈).