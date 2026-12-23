# Changed

## English

- Studio CAD worker: **a defeature refused because its time ran out now names the groups it had not decided.** Before, such a refusal could say "cannot remove 0 of the defeature's groups" with an empty `failed`, which left nothing to keep. Now `params.undecided` lists the groups the removal had neither removed nor found failing (`group`, `kind`, `size_mm`, `faces`), and the sentence says how many were not yet tried. Keeping them and those in `failed` lets the groups that went go again: on nist_ftc_08_asme1_rc at 5 mm, stopped after 0 to 20 kernel calls, every such replay succeeds. A refusal with time to spare, and every defeature that succeeds, gives the same reply as before.

## 한국어

- Studio CAD 작업기: **시간이 모자라 거부된 defeature가 아직 정하지 못한 그룹을 알려 줍니다.** 전에는 그런 거부가 `failed`를 비운 채 "0개의 그룹을 지울 수 없다"고 말할 수 있어 고객이 남겨 둘 것이 없었습니다. 이제 `params.undecided`가 지우지도 실패로 확인하지도 못한 그룹(`group`, `kind`, `size_mm`, `faces`)을 나열하고, 문장은 아직 시도하지 못한 그룹 수를 말합니다. 이 그룹과 `failed`의 그룹을 남겨 두면 지워졌던 그룹은 다시 지워집니다. nist_ftc_08_asme1_rc를 5 mm로 하여 커널 호출 0–20회 뒤에 멈추게 해 보면 그렇게 다시 재생한 경우가 모두 성공합니다. 시간이 남는 거부와 성공하는 모든 defeature는 응답이 전과 같습니다.
