# Fixed

## English

- `galerkin`, `simcase`: **species transport no longer refuses very short runs, and finds the physical root of very dilute mixtures.** The adaptive time steps had a smallest size measured by 1 s, so a run of 0.1 ns or less ended with "the step size fell below its floor". A steady solve that meets negative concentrations restarts from a well-mixed batch, whose error was measured by 1 mol/m³: below about 1e-12 mol/m³ the restart did nothing and the negative root came back. Both are now measured by the run and by the mixture. Runs of 1 s or longer from time 0 with concentrations above 1 mol/m³ are unchanged, and every solve of the existing tests keeps its bits but one that starts at −1 s, which moves by 6e-17. Steps now count the time from the start of the run: a run that starts late is no longer refused (1e-10 s from 1 s, or 1 s from 1e5 s), and a load switched at one of its `breakpoint_times` is no longer read on the wrong side (up to 5 % off, without a word, for 1 s in fixed steps from 1e7 s).

## 한국어

- `galerkin`, `simcase`: **화학종 수송이 아주 짧은 풀이를 거부하지 않고, 아주 묽은 혼합물에서도 물리적인 뿌리를 찾습니다.** 시간 적응 풀이의 가장 작은 걸음을 1 s에 견주어 정했기 때문에, 0.1 ns 이하의 풀이는 "the step size fell below its floor"로 끝났습니다. 정상 풀이가 음의 농도를 만나면 잘 섞인 회분에서 다시 시작하는데, 그 오차를 1 mol/m³에 견주었기 때문에 약 1e-12 mol/m³ 아래에서는 다시 시작해도 바뀌는 것이 없어 음의 뿌리를 돌려주었습니다. 이제 둘 다 풀이의 길이와 혼합물의 농도에 견줍니다. 0에서 시작해 1 s 이상 풀고 농도가 1 mol/m³를 넘는 풀이는 바뀌지 않으며, 기존 시험의 풀이는 −1 s에서 시작하는 하나(6e-17 바뀜)를 빼고 비트까지 같습니다. 이제 스텝은 계산의 시작부터 지난 시간을 셉니다. 그래서 늦게 시작하는 풀이(1 s부터 1e-10 s, 1e5 s부터 1 s)를 거부하지 않고, `breakpoint_times`에서 바뀌는 하중을 반대쪽에서 읽지 않습니다(1e7 s부터 1 s를 고정 스텝으로 풀 때 말없이 5 %까지 틀렸습니다).
