# Fixed

## English

- `galerkin.thermoviscous_acoustics`: **an impedance end beside no-slip walls is the impedance you give.** In the full model the gas is at rest in the corner of the end and the wall, so the end lost the flow of its last element and acted as a larger impedance: 6 % more in a tube with 4 cells across, 1.6 % more with 16. The solve now makes up for that flow, and the ratio is within 0.04 %. Recompute results of the full model that end in `specific_acoustic_impedance` beside no-slip walls on a mesh coarse across the end. The transmission losses of the shipped slit change by up to 0.001 dB.

## 한국어

- `galerkin.thermoviscous_acoustics`: **점착 벽 옆의 임피던스 끝이 입력한 임피던스와 같습니다.** 전체 모델에서 끝과 벽이 만나는 모서리의 기체는 멈춰 있으므로, 끝이 마지막 요소의 흐름을 잃고 더 큰 임피던스처럼 작용했습니다. 가로 요소가 4개인 관에서 6 %, 16개에서 1.6 % 컸습니다. 이제 풀이가 그 흐름을 메우며 비율의 오차는 0.04 % 안입니다. 점착 벽 옆에서 `specific_acoustic_impedance`로 끝나고 끝을 가로지르는 메시가 성긴 전체 모델 결과는 다시 계산하세요. 함께 제공하는 슬릿 예제의 투과 손실은 최대 0.001 dB 바뀝니다.
