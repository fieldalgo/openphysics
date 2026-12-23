# Fixed

## English

- `simcase` Studio: **an order 2 "unsolved" refusal no longer comes from a memory check that fits.** A check that fits (the compact bound `"n2"`, or a referee under the limit) gives the solve its factorization to fall back on, so the iteration can never be refused for want of one. The time-stopped refusal used to list `"n2"` among the methods that would advise a larger memory limit; that branch is now unreachable. Such an exception now gets the ordinary elastic refusal.

## 한국어

- `simcase` Studio: **2차 "unsolved" 거절이 더는 메모리 점검이 맞는 경우에서 나오지 않습니다.** 점검이 맞으면(간결한 한계 `"n2"`, 또는 한도 아래의 참고 계산) 풀이에 되돌아갈 분해가 있으므로, 분해가 없어서 반복이 거절되는 일은 생길 수 없습니다. 시간으로 멈춘 거절은 더 큰 메모리 한도를 권하는 방식 목록에 `"n2"`를 넣고 있었는데, 그 갈래는 이제 닿지 않습니다. 그런 예외는 이제 보통의 탄성 거절을 받습니다.
