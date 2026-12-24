# Fixed

## English

- `simcase`: **`mechanics.elasticity3d` documents with bolts, links or springs are checked for large deflection.** They skipped the check without a word. `W-SMALL-STRAIN` now also reports them, for the tightening of the bolts and for what the loads add to the tightened body, and says so when the check cannot be made. A bar held by a tight bolt can deflect 40 % less than the linear answer. Results are the same bits; a slender model that deflects enough takes one more linear solve.

## 한국어

- `simcase`: **볼트, 링크, 스프링이 있는 `mechanics.elasticity3d` 문서도 큰 처짐을 확인합니다.** 전에는 말없이 건너뛰었습니다. 이제 볼트를 조이는 것과 조인 물체에 하중이 더하는 것을 따로 보아 `W-SMALL-STRAIN`으로 알리고, 확인할 수 없으면 그렇게 말합니다. 꽉 조인 볼트가 잡은 봉은 선형 답보다 40 % 덜 휠 수 있습니다. 결과는 비트까지 같습니다. 가늘고 충분히 휘는 모델은 선형 풀이를 한 번 더 합니다.
