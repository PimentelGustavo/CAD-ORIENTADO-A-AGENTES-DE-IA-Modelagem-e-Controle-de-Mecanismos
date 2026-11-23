"""Extrai propriedades inerciais do Autodesk Fusion para blocos <inertial> do MJCF.

Deve ser executado dentro da sessão ativa do Autodesk Fusion (via ferramenta
`execute_python` do servidor `autodesk-fusion-mcp` ou aba Utilitários ->
Scripts e Complementos), onde os módulos `adsk.core` e `adsk.fusion` estão
disponíveis (Capítulo 8, Seção 8.5.1 / Listagem 8.5).
"""

import adsk.core, adsk.fusion

app = adsk.core.Application.get()
design = adsk.fusion.Design.cast(app.activeProduct)
acc = adsk.fusion.CalculationAccuracy.HighCalculationAccuracy

for body in design.rootComponent.bRepBodies:
    props = body.getPhysicalProperties(acc)
    m = props.mass                                  # kg
    com = [c * 1e-2 for c in props.centerOfMass.asArray()]  # cm -> m
    ok, I1, I2, I3 = props.getPrincipalMomentsOfInertia()
    I_si = [v * 1e-4 for v in (I1, I2, I3)]         # kg.cm^2 -> kg.m^2
    print(f'<inertial pos="{com[0]:.5f} {com[1]:.5f} {com[2]:.5f}" '
          f'mass="{m:.5f}" diaginertia="{I_si[0]:.6e} {I_si[1]:.6e} {I_si[2]:.6e}"/>')
