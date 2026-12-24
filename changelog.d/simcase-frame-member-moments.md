# Added

## English

- `simcase`: **a linear static frame says when a member's bending moment is too small.** `mechanics.frame3d` raises `W-SMALL-STRAIN` when the axial forces would add more than 10 % to a member's largest moment and that matters for its stress, also where the member hardly bows. Before, a slender column at 0.3 of its buckling load could have 1.4 times the reported moment without a word. Results are unchanged; a frame that is stable under 20 times its loads is not solved again.

## 한국어

- `simcase`: **선형 정적 골조가 부재의 휨 모멘트가 너무 작으면 알립니다.** `mechanics.frame3d`는 축력이 부재의 가장 큰 모멘트를 10 % 넘게 키우고 그것이 응력에 뜻이 있으면, 부재가 거의 휘지 않아도 `W-SMALL-STRAIN`를 냅니다. 전에는 좌굴 하중의 0.3배를 받는 가는 기둥의 모멘트가 알린 값의 1.4배인데도 말이 없을 수 있었습니다. 결과는 그대로이고, 하중의 20배에서도 안정한 골조는 다시 풀지 않습니다.
