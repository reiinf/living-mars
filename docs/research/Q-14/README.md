# Q-14 · Отражение поверхности, инея и аэрозолей — независимая проверка

Исследование от a43fc3c3988131e6e217a0ea655e43d1b1befb4b; Q13, предыдущие исследования и замороженная VIII остаются. Это не новая физическая глава.

- [Общий независимый аудит](audit/README.md): проверена сама исходная постановка координатора. Ранее сравнивали полусферический поток и направленную радианс; это не измеренный избыток истинного Bond. 1412 новых TES MY24/27 пар, 1223 с совместимым той же эпохи IR local τ, 105 широтных полос. Реальный угол наблюдения снижает bias +.0584→+.0215 при неизменном A/инея/τ. Нельзя объяснить это уменьшением альбедо грунта.
- [Поверхность](surface/README.md): источник атмосферно-скорректированной пространственной OMEGA отражательности, исходный численный архив недоступен. Независимый coarse figure-derived estimate ±60°, с uncertainty и маской, не выдаётся за оригинальный атлас. На общей новой map mask 990 строк / 89 полос меняет RMSE истинно направленной проверки .04791→.02043; weighted mean A не уменьшается (+.001531). Локальное экспериментальное улучшение, не доказанный глобальный энергетический сдвиг.
- [Фазовая оптика](optics/README.md): direct + multiple scatter photon transport, actual angle and normalized phase, multiple angle EPF, независимая интеграция о выходящем полушарии. HG граничный контроль и опубликованные side phase shapes; не подставлять яркость в качестве энергетического потока.
- [Иней/полярные параметры](ice/README.md): MCS broad LW emissivity отделена от apparent albedo; Mie derived optical sensitivity per finite frozen stock, coverage ≠ column mass. Не считать видимую late seasonal cap чистым CO₂: H₂O film.
- [Сопряжённая физика](carbon/README.md): сравнение на точно опубликованном Q13 frozen state, independent source checks, surface bounds/map/frost tests; only actual narrowed ε-only pair with same opening. Pressure improves toward 28.16%, RO stays near 6.91K, but OLR ∼105.69 vs111.7±2.4 and polar masses worsen. Absolute global optical/climate model **NO-GO**. No long new history or artificial heat. Independent budget 12 days no source passes.

### Reproduce
From clean Q13+Q14 checkout with previous Q10/Q11/Q12/frozen assets (not duplicated here):
```sh
sha256sum -c docs/research/Q-14/SHA256SUMS
node --test docs/research/Q-14/{audit,carbon,ice,optics,surface}/*.test.mjs
Q=docs/research/Q-14
python3 "$Q/audit/tes-new.py" --summary | cmp - "$Q/audit/tes-new-summary.json"
python3 "$Q/audit/join-dust.py" --summary | cmp - "$Q/audit/dust-new-summary.json"
node "$Q/audit/score-angle.mjs" | cmp - <(gzip -dc "$Q/audit/angle-results.json.gz")
node "$Q/audit/angle-energy.mjs" | cmp - "$Q/audit/angle-energy-results.json"
node "$Q/audit/verify-epsilon.mjs" | cmp - "$Q/audit/epsilon-check.json"
node "$Q/surface/score.mjs" | cmp - "$Q/surface/proxy-results.json"
node "$Q/ice/experiment.mjs" | cmp - "$Q/ice/results.json"
node "$Q/optics/run.mjs" | cmp - "$Q/optics/results.json"
```
All exact large previous climate CSVs omitted; individual source/regen paths and SHA in corresponding README. Published figures and raw third-party SNICAR optical constants not copied, only derived numerical values, independent primary NASA data slices and compact derived map. Re-fetch optional sources via exact primary links/checksums. 
