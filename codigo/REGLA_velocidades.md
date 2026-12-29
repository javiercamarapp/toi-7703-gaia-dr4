# Regla para aceptar el ajuste de velocidades de TOI-7703 (escrita el 29 dic 2026, antes de tener las visitas con fecha)
Programa: 10_fase_7703.py, sin cambiarlo despues de ver los datos. Si hay que cambiarlo, se dice y se dan los dos resultados.
**El ajuste es valido solo si se cumple todo:**
1. Quedan 60 o mas visitas validas, entre jul 2014 y ene 2020, con dispersion y error medio iguales a los del borrador (3.23 y 3.335 km/s) dentro de 0.1 km/s.
2. En 300 periodos ajenos, K/sK tiene dispersion entre 0.8 y 1.25 y promedio menor de 0.2 en valor absoluto.
3. Las senales inyectadas de 5, 8 y 13 MJ salen con sesgo menor de 0.5 MJ.
4. Las dos mitades de los datos (por fecha) dan masas que difieren menos de 3 sigma.
5. Quitar o poner las visitas atipicas no cambia la masa mas de 1 sigma (salvo la de -657 km/s, que siempre se quita).
**Que se dira segun el resultado (periodo 2.15 d; circular; estrella de 0.76 +- 0.09 Msol, se usa la masa 1 sigma mas alta para los limites):**
- p < 0.0027 y K > 0: "senal detectada, masa X +- Y". Con 3 sigma por debajo de 13 MJ: masa de planeta. Con 3 sigma por encima: enana cafe o estrella. Si no, no se decide.
- p >= 0.0027 y limite 3 sigma < 13 MJ: "si es real y orbita esta estrella, pesa menos de 13 MJ". Sigue siendo candidato: falta validarlo.
- p >= 0.0027 y limite 3 sigma >= 13 MJ: "no se decide entre planeta y enana cafe".
- K negativo con p (dos colas) < 0.0027: ajuste invalido o fase equivocada; no se da masa.
- Tambien se dan los numeros a 4.30 d, aunque TESS no apoya ese periodo.
