# Changed

## English

- `simcase`: **a frame node that lies on a member it does not join is a warning.** It was an information item, `I-NODE-ON-MEMBER`; it is `W-NODE-ON-MEMBER` now, so `--strict` stops at it. Where members only cross, give `"accept": {"W-NODE-ON-MEMBER": "reason"}` in the physics entry. `I-NODE-ON-MEMBER` remains for a frame too large for the check. Studio shows the warnings of a frame run above its values.

## 한국어

- `simcase`: **이어지지 않은 부재 위에 놓인 골조 절점이 경고가 되었습니다.** 정보 항목 `I-NODE-ON-MEMBER`이던 것이 이제 `W-NODE-ON-MEMBER`라서 `--strict`가 멈춥니다. 부재가 스쳐 지나갈 뿐이면 물리 항목에 `"accept": {"W-NODE-ON-MEMBER": "이유"}`를 적습니다. `I-NODE-ON-MEMBER`는 검사하기에 너무 큰 골조에만 남습니다. Studio는 골조 실행의 경고를 결과 값 위에 보입니다.
