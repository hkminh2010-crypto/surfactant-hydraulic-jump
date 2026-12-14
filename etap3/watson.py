"""Łącznik: moduł `watson` (film Watsona, kryteria skoku) leży w etap2/watson.py.
Ten plik ładuje go, żeby skrypty z etap3 mogły pisać `from watson import ...`
(zastępuje dawny symlink, który nie działa na Windows ani przy ręcznym wgrywaniu na GitHub)."""
import importlib.util as _ilu
from pathlib import Path as _Path

_sciezka = _Path(__file__).resolve().parents[1] / "etap2" / "watson.py"
_spec = _ilu.spec_from_file_location("_watson_etap2", _sciezka)
_m = _ilu.module_from_spec(_spec)
_spec.loader.exec_module(_m)
globals().update({k: v for k, v in vars(_m).items() if not k.startswith("__")})
