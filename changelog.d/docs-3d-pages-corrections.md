# Fixed

## English

- Docs: **the 3D heat and Joule pages state what the tree prints.** Re-measured values replace older ones (the 3D transient long-time check, the Joule check against steady heat, the estimates of the refined-oxide meshes and the diagnostic count), and rounding-level values are worded as observations under their gate. The thin oxide is about one tetrahedron layer at all three mesh sizes, and `I-THIN-LAYER` names the oxide and the via. The memory note gives how it was measured (platform, date, the run sizes and how the slope is formed) next to the 56 B per value of the float64 histories. Studio's 3D view draws and meshes any 3D geometry but runs only `thermal.steady3d`; the README, the overview and the transient and Joule pages now say so. Korean pages and fragments use 열률 for a heat rate (W). [3D transient heat](docs/packages/simcase/thermal_transient3d.md), [3D steady heat](docs/packages/simcase/thermal_steady3d.md), [3D Joule heating](docs/packages/simcase/joule_steady3d.md).

## 한국어

- 문서: **3D 열·Joule 쪽이 트리가 출력하는 값을 적습니다.** 다시 잰 값이 이전 값을 바꿉니다(3D 과도의 장시간 검사, Joule과 정상 열의 비교, 산화막을 세분한 메시의 추정, 진단 수). 반올림 수준의 값은 게이트 아래의 관찰로 적습니다. 얇은 산화막은 세 메시 크기 모두에서 사면체 약 한 층이며, `I-THIN-LAYER`는 산화막과 비아를 알립니다. 메모리 설명은 잰 방법(플랫폼, 날짜, 실행 크기, 기울기를 낸 방법)을 float64 이력의 값 하나당 56 B 옆에 적습니다. Studio의 3D 보기는 어떤 3D 형상이든 그리고 메시하지만 실행은 `thermal.steady3d`만 합니다. README, 개요, 과도·Joule 쪽이 이제 그렇게 말합니다. 한국어 쪽과 조각은 열률(W)을 씁니다. [3D 과도 열](packages/simcase/thermal_transient3d.md), [3D 정상 열](packages/simcase/thermal_steady3d.md), [3D Joule 가열](packages/simcase/joule_steady3d.md).
