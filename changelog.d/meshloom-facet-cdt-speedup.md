# Changed

## English

- `meshloom`: **facet triangulation is faster on facets with many holes, with identical output.** The loop simplicity check tests only edge pairs that share a grid cell instead of every pair, and `incircle_plane` uses a floating-point filter with an exact fallback. On 180 facet inputs the triangles and refusal messages are byte-identical to before, and so are the `generate3d` meshes of 92 small-angle and coplanar inputs. Facets with 64 or more holes, near-wall holes and nested rings run 13 times faster as a geometric mean (4.5–51 times; 1,000 holes of 64 sides: 56 s to 1.6 s). No other input of 1 ms or more is slower, by an in-process A/B comparison. [meshloom overview](docs/packages/meshloom/overview.md).

## 한국어

- `meshloom`: **구멍이 많은 면의 삼각 분할이 빨라졌고, 출력은 같습니다.** 고리 단순성 검사가 모든 변 쌍 대신 같은 격자 칸을 지나는 쌍만 보고, `incircle_plane`은 부동소수 필터를 쓰다가 한계 안이면 정확 계산으로 넘어갑니다. 면 입력 180개에서 삼각형과 거절 문구가 바이트까지 같고, 작은 각·같은 평면 입력 92개의 `generate3d` 메시도 같습니다. 구멍 64개 이상, 벽에 가까운 구멍, 겹친 고리 입력은 기하평균 13배(4.5–51배; 64각형 구멍 1,000개: 56 s → 1.6 s) 빨라졌습니다. 1 ms 이상인 다른 입력은 한 프로세스 안 A/B 비교에서 느려진 것이 없습니다. [meshloom 개요](packages/meshloom/overview.md).
