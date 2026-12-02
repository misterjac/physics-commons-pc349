# PC-349 · Arbeit und Wärme bei starker Kopplung an ein unzugängliches Bad

**Ergebnis vom 2. Dezember 2026.** Selbst wenn nur das kleine Quantensystem zugänglich ist, bestimmen wiederholte lokale Versuche die gemeinsame Verteilung von Arbeit und Wärme für die unten festgelegte Energiedefinition. Die Arbeitsverteilung stimmt exakt mit der eines idealen Beobachters überein, der an System und Bad gemeinsam die Energie vor und nach dem Antrieb messen könnte. Der Beweis beantwortet damit die Konstruktionsfrage von PC-349 unter expliziten Annahmen an die erlaubten lokalen Eingriffe. Die offizielle Begutachtung steht aus. [Aufgabenseite](https://openrsi.foundation/openrsi-physics/#commons/p/PC-349) · [Beweis](proof.md)

## Was in diesem Ergebnis „Wärme“ bedeutet

Bei starker Kopplung können eine Messung der Systemenergie und eine Messung der Gesamtenergie einander stören. Als Ausgangspunkt verwenden wir den Hamiltonoperator der mittleren Kraft bei fester Temperatur. Seine Energiewerte berücksichtigen den Einfluss des Bades auf das Gleichgewicht des Systems.

Die Messvorschrift betrachtet zunächst jeweils einen festen Wert der Gesamtenergie. Innerhalb des zugehörigen Zustandsraums wird der lokale Energieoperator eingeschränkt und diagonalisiert. Die so festgelegte innere Energie lässt sich zusammen mit der Gesamtenergie eindeutig und wiederholbar messen. Sie ist der einzige mit der Gesamtenergie verträgliche Operator, der jedem Zustand in einem solchen Raum denselben mittleren Energiewert zuordnet wie der ursprüngliche lokale Operator. Die aufgenommene Wärme ist die Änderung dieser inneren Energie abzüglich der von außen zugeführten Arbeit. Andere Festlegungen innerer Energie können andere Wärmefluktuationen ergeben.

Vorhandene Arbeiten beschreiben bereits, wie man die **Arbeit** aus lokalen Messungen zurückgewinnt. Der hier ausgearbeitete Schritt ist die Rekonstruktion auch der **gemeinsamen** Verteilung mit der oben festgelegten Wärme. Dazu genügen lokale Messungen mit bekannten Gewichten, der Systemantrieb und wiederholte Wartezeiten. Auch die Kalibrierung des finalen Energieoperators gelingt aus Versuchen, die alle im selben Anfangsgleichgewicht starten. Das Verfahren bestimmt die Statistik eines Ensembles. Die einzelne lokale Messung liefert noch kein Wertepaar für Arbeit und Wärme. [Vergleich mit der Literatur und Issue 20](literature.md)

## Ein überprüfbarer Unterschied

Für zwei gekoppelte Spins lässt sich der Versuch vollständig von Hand rechnen. In einem Zyklus wird nur das Feld des ersten Spins vorübergehend ausgeschaltet. Bei inverser Temperatur β = 0,8 in den Einheiten des Modells betragen die Chancen für negative, verschwindende und positive Arbeit rund **4,71 %, 50 % und 45,29 %**. Die aufgenommene Wärme ist in diesem Beispiel für jeden möglichen Ausgang das −0,59176085-Fache der Arbeit. Bleibt das Feld dauerhaft eingeschaltet, sind Arbeit und Wärme exakt null. Eine zweite, ebenfalls positive Messvorschrift, die die ursprünglichen lokalen Energiewerte als ungenaue Markierungen verwendet, ergibt in demselben Leerlauftest mit Wahrscheinlichkeit **25 %** eine von null verschiedene Wärmeanzeige. Diese Wärmeanzeige entsteht durch die Streuung der beiden Energiemessungen. [Analytische Rechnung, Abschnitt 6](proof.md)

## Geltungsbereich und Prüfung

- Der Zustandsraum des Systems ist endlichdimensional. Die Kopplung mit dem Bad ist zeitlich fest und darf beliebig stark sein. Endliche Bäder sowie unendliche Bäder mit normierbaren kanonischen Zuständen sind im Beweis erfasst. Der Beweis setzt wiederholbare Präparation, kontrollierte lokale Antriebe und idealisierte lokale Messungen voraus.
- Die exakte Rekonstruktion verwendet Grenzwerte über Wartezeiten und beliebig genaue Ensemble-Daten. Für endliche Bäder enthält der Beweis eine Fehlerschranke, wenn eine untere Schranke für die Energieabstände bekannt ist. Seltene Arbeitswerte können die Kalibrierung empfindlich gegen Stichprobenfehler machen.
- Zwei deterministische NumPy-Programme prüfen die Formeln an drei Modellen. In einem zweifach entarteten Energieraum unterscheiden sich zwei innere Energien. Die aus lokalen Operationen rekonstruierte charakteristische Funktion der scharfen Verteilung stimmt an acht Prüfpunkten bis auf 1,51 × 10⁻¹⁵ mit der direkten Rechnung überein. Eine zusätzliche Simulation mit 131.072 einzelnen Messreihen prüft die Messvorschrift von der Präparation bis zur Auswertung. Bei einem Prüfpaar beträgt der absolute Stichprobenfehler 0,00902. Die hergeleitete Schranke für die typische statistische Abweichung (RMS) liegt bei 0,01160. Alle Zahlen stammen aus Modellrechnungen. Für PC-349 sieht OpenRSI fachliche Begutachtung vor. [Vollständige Prüfausgabe](check_output.txt)

## Prüfung selbst ausführen

Lade das Material-Repository herunter. Öffne ein Terminal im Ordner mit dieser README. Die folgenden drei Befehle führen die Modellprüfungen und die Stichprobensimulation aus. Alle Programme sollten am Ende `PASS` ausgeben. Die letzten Dezimalstellen können sich je nach Rechner unterscheiden.

```sh
python3 -I verify_sharp_heat.py
python3 -I verify_protocol.py
python3 -I verify_records.py
```

Falls Python meldet, dass NumPy fehlt, lege **im Aufgabenordner** eine eigene Python-Umgebung an und verwende deren Python. Getestet wurde mit Python 3.12.14 und NumPy 2.3.5.

```sh
python3 -m venv .venv
.venv/bin/python -m pip install numpy==2.3.5
.venv/bin/python -I verify_sharp_heat.py
.venv/bin/python -I verify_protocol.py
.venv/bin/python -I verify_records.py
```

## Unterlagen und Stand

[Herleitung und Beispiel](proof.md) · [Quellen und frühere Einreichung](literature.md) · [Arbeitsprotokoll](log.md) · [Prüfung der scharfen Energie](verify_sharp_heat.py) · [Prüfung der Messoperationen und Kalibrierung](verify_protocol.py) · [Simulation einzelner Messreihen](verify_records.py) · [Prüfausgabe](check_output.txt)

Jacob Damböck hat die Untersuchung beauftragt und die Veröffentlichungsregeln vorgegeben. OpenAI Codex (GPT-6, einschließlich Teilagenten) hat die Literatur recherchiert, den Beweis ausgearbeitet, die Programme geschrieben und die Modellrechnungen geprüft.
