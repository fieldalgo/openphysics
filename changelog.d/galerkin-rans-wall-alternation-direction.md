# Fixed

## English

- `galerkin`: **the RANS wall-shear alternation warning no longer takes a change in the direction in which wall edges are listed for an alternation, and no longer misses a long alternating stretch when a shorter one has more edges.** A smooth wall whose edges were listed in both directions warned of an alternation of about 100 %, and a short sawtooth over many small edges near one end hid a long one over most of the wall. The message now also asks for a solve on a second mesh before the wall shear is used. [RANS](docs/packages/galerkin/rans.md#results).

## 한국어

- `galerkin`: **RANS 벽 전단 교대 경고가 벽 모서리가 적힌 방향의 바뀜을 교대로 보지 않고, 모서리가 더 많은 짧은 줄 때문에 긴 교대 구간을 놓치지 않습니다.** 모서리가 두 방향으로 섞여 적힌 매끈한 벽은 약 100 %의 교대를 경고했고, 한쪽 끝의 작은 모서리 여럿에 걸친 짧은 톱니가 벽 대부분에 걸친 긴 톱니를 가렸습니다. 메시지는 이제 벽 전단을 쓰기 전에 두 번째 메시에서 풀어 비교하라고도 합니다. [RANS](packages/galerkin/rans.md#결과).
