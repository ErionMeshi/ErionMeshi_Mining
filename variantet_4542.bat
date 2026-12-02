@echo off
REM Variante te startit 4542 (beam 250) me parametra te ndryshem: secili jep nje zinxhir tjeter.
REM best.json ndryshon VETEM nese del me mire. Mund ta ndalesh me Ctrl+C ne cdo kohe.
cd /d "%~dp0"
python beam_search.py --beam 250 --start-id 4542 --rounds 0 --jobs 4 --lt 0.003 --out best.json
python beam_search.py --beam 250 --start-id 4542 --rounds 0 --jobs 4 --lt 0.005 --out best.json
python beam_search.py --beam 250 --start-id 4542 --rounds 0 --jobs 4 --lf 0.22 --out best.json
python beam_search.py --beam 250 --start-id 4542 --rounds 0 --jobs 4 --lf 0.40 --out best.json
python beam_search.py --beam 250 --start-id 4542 --rounds 0 --jobs 4 --gamma 0.3 --out best.json
python beam_search.py --beam 250 --start-id 4542 --rounds 0 --jobs 4 --gamma 0.8 --out best.json
echo Mbaruan te gjitha variantet.
pause
