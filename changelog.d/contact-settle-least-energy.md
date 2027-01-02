# Fixed

## English

- simcase: **A contact whose states go round settles where the bodies are held by their supports.** Where the contact solve would be refused `contact_settle` (its states coming back, a state's pressures not converging, or its limit passed), it takes once the state of the least energy and judges it as any other, to the same tolerance; a tube pressed into a ring from inside, both held at one end, now solves at order 1 from h 1.5 mm down, and runs that solved before run as they did, their records unchanged; so does a soft block against a stiff one pulled apart, where GMRES did not converge. After that state, a vertex whose normal components are held by supports on both sides is solved where they leave no gap there and refused `contact_settle`, naming the pair and the overlap, where they hold the two sides into each other. A `contact_settle` refusal now gives in `iterations` the number of states the solve tried, not null. See [the CAD document v17 page](docs/packages/simcase/cad_document_v17.md).

## 한국어

- simcase: **상태가 도는 접촉이, 바디가 자기 지지로 잡혀 있으면 맺힙니다.** 접촉 풀이가 `contact_settle`로 거절될 곳에서(상태가 돌아오거나, 한 상태의 압력이 수렴하지 않거나, 한도를 넘을 때) 가장 작은 에너지의 상태를 한 번 잡아 다른 상태처럼 같은 허용으로 판단합니다. 안에서 고리로 눌리며 한 끝에서 함께 잡힌 관이 이제 1차에서 h 1.5 mm 아래로도 풀리고, 전에 풀리던 실행은 전처럼 돌고 기록도 그대로입니다. 떼어 당긴 무른 블록과 단단한 블록도 GMRES가 수렴하지 않던 곳에서 풀립니다. 그 상태 뒤에, 법선 성분이 두 쪽 모두 지지에 잡힌 꼭짓점은 지지가 거기 틈을 남기지 않으면 풀고, 두 쪽을 서로 밀어 넣으면 짝과 겹침을 대며 `contact_settle`로 거절합니다. `contact_settle` 거절은 이제 `iterations`에 null 대신 풀이가 해 본 상태의 수를 줍니다. [CAD 문서 v17 쪽](packages/simcase/cad_document_v17.md)을 보십시오.
