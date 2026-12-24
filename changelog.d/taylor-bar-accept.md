# Changed

## English

- `simcase`: the example `explicit_taylor_bar.json` accepts its `W-EXPLICIT-PLASTIC-SHOCK` with a reason in numbers, so `simcase run --strict` passes on it. The engine's default artificial viscosity on the same mesh changes the largest plastic strain by −11 %, the foot radius by −6 % and the length by +0.7 %; the coarse mesh costs more. The solution is unchanged. [3D explicit dynamics documents](docs/packages/simcase/mechanics_explicit3d.md).

## 한국어

- `simcase`: 예제 `explicit_taylor_bar.json`이 자신의 `W-EXPLICIT-PLASTIC-SHOCK`를 수가 적힌 까닭과 함께 인정하므로 `simcase run --strict`가 통과합니다. 같은 메시에서 엔진의 기본 인공 점성은 가장 큰 소성 변형률을 −11 %, 발 반지름을 −6 %, 길이를 +0.7 % 바꿉니다. 거친 메시의 몫이 더 큽니다. 해는 그대로입니다. [3D 양해법 동역학 문서](packages/simcase/mechanics_explicit3d.md).
