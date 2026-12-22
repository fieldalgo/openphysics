# Changed

## English

- `simcase`: **The CAD worker finds the contacts of a body that touches many others a group at a time.** A flip-chip package's underfill touches every bump, the substrate and the die; the worker used to imprint and sample the whole underfill once for each of them, so the time grew with the square of the bump count. It now puts such a body's partners in groups of bodies apart from one another, and imprints, samples and intersects the body once per group; where every face of a partner that the body touches is touched whole, the partner's side comes from the same pass. A group the kernel cannot answer falls back to its pairs, and an overlap is named by the pair that names it today. Every reply of the CAD tests and of the 64-, 144- and 256-bump packages is byte for byte the same as before; the contacts of the 256-bump package take about 7.5 s instead of about 340 s.

## 한국어

- `simcase`: **CAD 작업기는 여러 몸체와 맞닿는 몸체의 접촉을 묶음 단위로 찾습니다.** 플립칩 패키지의 언더필은 모든 범프, 기판, 다이와 맞닿습니다. 작업기는 그 하나하나마다 언더필 전체를 임프린트하고 표본을 뽑았으므로, 시간이 범프 수의 제곱으로 늘었습니다. 이제 그런 몸체의 상대를 서로 떨어진 몸체들의 묶음으로 나누고, 묶음마다 한 번씩 몸체를 임프린트하고 표본을 뽑고 교차시킵니다. 몸체가 닿는 상대의 면이 모두 통째로 닿으면 상대 쪽도 같은 계산에서 얻습니다. 커널이 답하지 못한 묶음은 쌍별 계산으로 돌아가며, 겹침은 지금 그것을 이르는 쌍으로 이릅니다. CAD 시험과 범프 64, 144, 256개 패키지의 모든 응답은 이전과 바이트까지 같고, 범프 256개 패키지의 접촉은 약 340초 대신 약 7.5초가 걸립니다.
