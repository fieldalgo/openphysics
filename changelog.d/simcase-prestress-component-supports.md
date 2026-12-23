# Added

## English

- `simcase`: **supports by component in the documents of frequencies under static load and of rotating bodies.** `prescribed_displacement` holds chosen components of the vibrating body at zero and the new `prestress_displacement` those of the static solve, so a shaft on pinned ends can be written. `W-PRESTRESS-SUPPORT-RELEASED` names the components that only the static solve holds, and `simcase run --strict` ends with 3 on it. A shaft that is free to slide along its axis is refused; the message suggests half a model and says that the second and fourth critical speeds are then missing. [Supports by component](docs/packages/simcase/mechanics_rotating_modes3d.md#supports-by-component).

## 한국어

- `simcase`: **정적 하중을 받는 고유진동수 문서와 회전체 문서의 성분별 지지.** `prescribed_displacement`는 진동하는 물체의 고른 성분을, 새 키 `prestress_displacement`는 정적 풀이의 성분을 0에 붙잡습니다. 그래서 양 끝이 핀인 축을 적을 수 있습니다. `W-PRESTRESS-SUPPORT-RELEASED`는 정적 풀이만 잡은 성분의 이름을 말하고, `simcase run --strict`는 이 경고에 종료 코드 3을 냅니다. 축 방향으로 미끄러지는 축은 거부하며, 절반 모델을 권하면서 그러면 둘째와 넷째 임계 회전수가 빠진다고 알립니다. [성분별 지지](packages/simcase/mechanics_rotating_modes3d.md#성분별-지지).
