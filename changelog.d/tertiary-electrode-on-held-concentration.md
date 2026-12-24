# Fixed

## English

- `simcase`: **`electrochemistry.tertiary2d` refuses an electrode on mesh edges whose concentration another name holds.** With `electrodes` under one name and, under another on the same edges (a side and a selection on it), `bulk` or a `prescribed_concentration` of a species the reaction makes or uses, that species' part of the reaction was dropped there without a word; under one name this was refused already. **Check documents whose boundary names overlap in this way.** The other pairs of boundary keys that 2D documents take under two names were tried, and no other condition was found dropped. [Electrochemistry](docs/packages/simcase/electrochemistry2d.md).

## 한국어

- `simcase`: **`electrochemistry.tertiary2d`가 다른 이름이 농도를 지정한 메시 변의 전극을 거절합니다.** 같은 변(변과 그 위의 선택)에 한 이름으로 `electrodes`를, 다른 이름으로 `bulk`나 그 반응이 만들거나 쓰는 화학종의 `prescribed_concentration`을 주면 반응의 그 몫이 알림 없이 사라졌습니다. 한 이름으로 주면 전부터 거절했습니다. **경계 이름이 이렇게 겹치는 문서를 확인하세요.** 2D 문서가 두 이름으로 받는 다른 경계 키 쌍도 시험했고, 사라지는 조건은 더 찾지 못했습니다. [전기화학](packages/simcase/electrochemistry2d.md).
