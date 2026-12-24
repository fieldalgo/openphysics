# Changed

## English

- Studio CAD: **a model over the element limit is refused at once when it is asked again.** The server kept the count before meshing only when it was within the limit, so the same request counted anew each time, 33 s on NIST CTC-02 at the default size. It now keeps a count over the limit like any other, with the refusal's numbers, also for the larger sizes the count route tries. [Stage 7d2 section 6](docs/packages/simcase/cad_stage7d2.md).

## 한국어

- Studio CAD: **요소 한계를 넘는 모델은 다시 물으면 곧바로 거부합니다.** 서버는 메시 전에 센 수를 한계 안일 때만 간직해, 같은 요청을 매번 다시 셌고, 기본 크기의 NIST CTC-02에서는 33초가 들었습니다. 이제 한계를 넘는 수도 다른 수처럼 거부에 쓰는 수와 함께 간직하며, 셈 경로가 시도하는 더 큰 크기에도 그렇습니다. [7d2단계 6절](packages/simcase/cad_stage7d2.md).
