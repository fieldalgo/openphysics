# Changed

## English

- `simcase`: an electrochemistry document whose Newton solve does not converge is refused with `E-SOLVE-STOPPED` at `physics.<entry>`, in the engine's words (its iteration and relative residual) and with one next step, instead of raising the engine's `ElectrochemistryConvergenceError` to the caller. For a transient run the refusal says that one of the study times failed; the engine does not name the step.

## 한국어

- `simcase`: Newton 풀이가 수렴하지 않는 전기화학 문서는 엔진의 `ElectrochemistryConvergenceError`를 호출한 쪽으로 올리는 대신 `physics.<entry>`에서 `E-SOLVE-STOPPED`로 거부되고, 엔진의 말(반복 번호와 상대 잔차)과 다음 단계 하나를 담습니다. 시간에 따른 실행에서는 해석 시간 가운데 하나에서 실패했다고 말합니다. 엔진이 어느 걸음인지 알려 주지 않습니다.
