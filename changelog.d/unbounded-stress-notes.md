# Added

## English

- A 3D elastic run says when its largest stress stands at an edge where the exact stress has no upper limit: `I-STRESS-UNBOUNDED`. Such an edge is a re-entrant one, the border of a support, a joint or a shear load, or the border between two materials. The value there grows with every finer mesh, so the note names the place and what to read instead. It looks only around the largest stress, makes no second solve and changes no answer. Studio lists it with the warnings of a run. See [what a 3D run says by itself](docs/packages/simcase/mesh_check.md#what-a-3d-run-says-by-itself).
- The transient flow types and `flow.particles3d` give the steady flows' `I-CORNER-MAXIMA` where prescribed velocities that differ meet: the largest pressure there grows with every finer mesh.

## 한국어

- 3D 탄성 실행이, 최대 응력이 정확한 응력에 한계가 없는 모서리에 있으면 말합니다: `I-STRESS-UNBOUNDED`. 안쪽 모서리, 지지·이음·전단 하중의 가장자리, 두 재료의 경계가 그런 곳입니다. 그곳의 값은 메시를 줄일 때마다 커지므로, 어디인지와 대신 무엇을 읽을지 알려 줍니다. 최대 응력의 둘레만 보고, 두 번째 풀이를 하지 않으며, 답을 바꾸지 않습니다. Studio는 실행의 경고와 함께 보여 줍니다. [3D 실행이 스스로 말하는 것](packages/simcase/mesh_check.md#3d-실행이-스스로-말하는-것)을 보십시오.
- 과도 유동 유형과 `flow.particles3d`도, 서로 다른 속도를 준 경계가 만나는 곳에서 정상 유동의 `I-CORNER-MAXIMA`를 냅니다. 그곳의 최대 압력은 메시를 줄일 때마다 커집니다.
