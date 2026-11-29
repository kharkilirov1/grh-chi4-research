# Внешние файлы, которые стоит доложить в репозиторий вручную

После распаковки архива скопируй сюда файлы, которые лежат вне текущей ВМ:

1. **[ВЛОЖЕНО → `chain/` (состояние, сертификаты, логи, движки cert5/cert6/cert7, драйверы)] Цепочка Клода `[14, 28.16]` (с Windows-машины):**
   `C:\Users\Kharki\projects\rh-weil-chain\` → `chain_state.json`, `chain_odd_*.json`, `chain_even_*.json`.
2. **[ВЛОЖЕНО → `analysis_claude/reports/v2,v3`, код в `analysis_claude/code/`] Аналитические отчёты и архивы Клода (V2):**
   - `lemmas_I1_I3.md` + `weil_gap_code_v2.zip`
   - `L1_L2_approaches.md` + `weil_gap_code_v3.zip`
3. **[ВЛОЖЕНО → `analysis_claude/reports/v1_report_weil_gap.md`, код в `analysis_claude/code/`] Материалы Опуса (J/J*):**
   - `report_weil_gap.md` + `weil_gap_code.zip`
4. **[НЕ ВЛОЖЕНО — нужен ручной перенос] Скрипт Аргона (как референс обратного Холецкого до доработки хвоста):**
   - `cert_chain_27_61.py`, `cert_chain_27_61_ckpt.json`, `strict_interval_certificates_27_61.md`


Дополнительно вложено: `analysis_claude/reports/v4_P_L2_paths.md` (пути к (P) и L2), логи и json-данные всех прогонов. Архивы `weil_gap_code*.zip` распакованы в `analysis_claude/{code,data,logs}` (без дублей и без двух забракованных скриптов, см. `analysis_claude/README.md`).
