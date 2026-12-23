# Fixed

## English

- `galerkin.thermoviscous_acoustics`: **four inputs that went unnoticed now say so.** A coarse element behind a fine one at a wall warns (half a boundary layer followed by 9.5 overstated the attenuation by a third); a solve without a drive warns instead of returning zeros; an `ambient_temperature` below 60 K is refused with a hint about degrees Celsius when no gas could have the other properties there, and otherwise warns (helium at 20 K is a gas), also in `acoustics.thermoviscous2d` documents; `slip_walls=None` is refused by name.

## 한국어

- `galerkin.thermoviscous_acoustics`: **눈에 띄지 않던 네 가지 입력을 이제 알립니다.** 벽의 고운 요소 바로 뒤에 성긴 요소가 있으면 경고합니다(경계층 절반 다음에 9.5배 요소가 오면 감쇠가 3분의 1쯤 커졌습니다). 구동이 없으면 0을 그냥 돌려주지 않고 경고합니다. 60 K보다 낮은 `ambient_temperature`는 다른 물성이 그 온도의 기체일 수 없으면 섭씨로 준 것이 아닌지 묻는 말과 함께 거절하고, 그렇지 않으면(20 K의 헬륨은 기체입니다) 경고하며, `acoustics.thermoviscous2d` 문서도 같습니다. `slip_walls=None`은 이름을 밝혀 거절합니다.
