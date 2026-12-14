"""Otimização SIMP de placa 200 x 50 mm sob compressão (Q4, tensão plana).
Versão independente e acelerada do modelo do TCC. Requer numpy, scipy, matplotlib.
Unidades: N, mm, MPa. NÃO considera flambagem.
"""
import csv
from pathlib import Path
import numpy as np
from scipy.sparse import coo_matrix, csr_matrix
from scipy.sparse.linalg import spsolve
from scipy.spatial import cKDTree
import matplotlib.pyplot as plt

# CONFIGURAÇÃO — modificar aqui para novos experimentos
LX, LY, NX, NY = 200., 50., 80, 20
E, NU, ESPESSURA = 70000., 0.33, 1.
FORCA_TOTAL = -500.0
VOLFRAC, PENAL, RHO_MIN = 0.70, 3., 1e-3
RMIN, MOVE, TOL, MAX_ITER = 7.5, 0.2, 0.01, 200
PASTA_SAIDA = Path('resultados_compressao_70pct')


def malha():
    xs = np.linspace(0, LX, NX + 1)
    ys = np.linspace(0, LY, NY + 1)
    xx, yy = np.meshgrid(xs, ys)
    nodes = np.column_stack((xx.ravel(), yy.ravel()))
    el = []
    for j in range(NY):
        for i in range(NX):
            a = j * (NX + 1) + i
            el.append((a, a+1, a+NX+2, a+NX+1))
    return nodes, np.array(el, dtype=int)


def rigidez_q4(coords):
    D = E/(1-NU**2)*np.array([[1,NU,0],[NU,1,0],[0,0,(1-NU)/2]])
    ke = np.zeros((8,8))
    for xi in (-1/np.sqrt(3), 1/np.sqrt(3)):
        for eta in (-1/np.sqrt(3), 1/np.sqrt(3)):
            dx = .25*np.array([-(1-eta), 1-eta, 1+eta, -(1+eta)])
            de = .25*np.array([-(1-xi), -(1+xi), 1+xi, 1-xi])
            J = np.array([[dx@coords[:,0],dx@coords[:,1]],
                          [de@coords[:,0],de@coords[:,1]]])
            det = np.linalg.det(J)
            if det <= 0: raise ValueError('Jacobiano inválido')
            grads = np.linalg.solve(J, np.vstack((dx,de)))
            B = np.zeros((3,8))
            B[0,0::2] = grads[0]
            B[1,1::2] = grads[1]
            B[2,0::2] = grads[1]
            B[2,1::2] = grads[0]
            ke += B.T @ D @ B * det * ESPESSURA
    return ke


def dados_forca_e_apoio(nodes):
    F = np.zeros(2*len(nodes))
    right = np.where(np.isclose(nodes[:,0], LX))[0]
    right = right[np.argsort(nodes[right,1])]
    q = FORCA_TOTAL / LY  # N/mm, carga linear total
    for a,b in zip(right[:-1],right[1:]):
        f = q*(nodes[b,1]-nodes[a,1])/2
        F[2*a] += f
        F[2*b] += f
    left = np.where(np.isclose(nodes[:,0], 0.))[0]
    fixed = np.sort(np.r_[2*left,2*left+1])
    free = np.setdiff1d(np.arange(len(F)),fixed)
    return F, fixed, free, right


def matriz_filtro(centros):
    arvore = cKDTree(centros)
    pares = arvore.query_ball_point(centros, RMIN)
    ii, jj, vv = [], [], []
    for i, vizinhos in enumerate(pares):
        for j in vizinhos:
            peso = RMIN - np.linalg.norm(centros[i]-centros[j])
            if peso > 0:
                ii.append(i); jj.append(j); vv.append(peso)
    H = coo_matrix((vv,(ii,jj)),shape=(len(centros),len(centros))).tocsr()
    return H, np.asarray(H.sum(axis=1)).ravel()


def atualizar_oc(rho, dc, volume):
    lo, hi = 0., 1e5
    while hi-lo > 1e-10:
        mid = (lo+hi)/2
        fator = np.sqrt(np.maximum(1e-30, -dc/max(mid,1e-30)))
        novo = np.maximum(RHO_MIN,np.maximum(rho-MOVE,
               np.minimum(1.,np.minimum(rho+MOVE,rho*fator))))
        if novo.mean() > volume: lo = mid
        else: hi = mid
    return novo


def executar():
    PASTA_SAIDA.mkdir(exist_ok=True)
    nodes, elements = malha()
    nels = len(elements)
    edof = np.column_stack((2*elements[:,0],2*elements[:,0]+1,
                            2*elements[:,1],2*elements[:,1]+1,
                            2*elements[:,2],2*elements[:,2]+1,
                            2*elements[:,3],2*elements[:,3]+1))
    # Pré-calcula rigidez elementar (todos elementos são idênticos na malha retangular).
    ke = rigidez_q4(nodes[elements[0]])
    rows = np.repeat(edof,8,axis=1).ravel()
    cols = np.tile(edof,(1,8)).ravel()
    F, fixed, free, right = dados_forca_e_apoio(nodes)
    H, Hs = matriz_filtro(nodes[elements].mean(axis=1))
    rho = np.full(nels,VOLFRAC)
    historico = []
    print(f'Malha: {len(nodes)} nós, {nels} Q4; força = {F[0::2].sum():.2f} N')
    for it in range(1,MAX_ITER+1):
        rig = rho**PENAL  # reproduz fator_simp original
        values = (rig[:,None,None]*ke[None,:,:]).ravel()
        K = coo_matrix((values,(rows,cols)),shape=(len(F),len(F))).tocsr()
        U = np.zeros_like(F)
        U[free] = spsolve(K[free][:,free],F[free])
        ue = U[edof]
        ce = np.einsum('ei,ij,ej->e',ue,ke,ue)
        compliance = float(F@U)
        compliance_elementos = float(np.sum(rig*ce))
        if not np.isclose(compliance,compliance_elementos,rtol=1e-8):
            raise RuntimeError('Inconsistência de compliance')
        dc = -PENAL*rho**(PENAL-1)*ce
        # Filtro de sensibilidades original: H@(rho*dc)/(rho*Hs)
        dc_f = (H@(rho*dc))/(np.maximum(rho,1e-12)*Hs)
        novo = atualizar_oc(rho,dc_f,VOLFRAC)
        mudanca = float(np.max(np.abs(novo-rho)))
        rho = novo
        historico.append((it,compliance,float(rho.mean()),mudanca))
        print(f'Iteração {it:3d} | C={compliance:.8f} N.mm | vol={rho.mean():.5f} | mudança={mudanca:.6f}',flush=True)
        if mudanca < TOL:
            print('Convergência pelo critério de mudança de densidade.')
            break
    # Recalcula resposta para densidades FINAIS (evita reportar C de iteração anterior).
    rig = rho**PENAL
    K = coo_matrix(((rig[:,None,None]*ke[None,:,:]).ravel(),(rows,cols)),shape=(len(F),len(F))).tocsr()
    U = np.zeros_like(F)
    U[free] = spsolve(K[free][:,free],F[free])
    R = K@U-F
    c_final = float(F@U)
    print(f'FINAL: compliance={c_final:.9f} N.mm; volume={rho.mean():.6f}; '
          f'ux médio borda direita={U[2*right].mean():.9f} mm; '
          f'reação x={R[fixed][0::2].sum():.6f} N')
    with open(PASTA_SAIDA/'historico.csv','w',newline='',encoding='utf-8') as arq:
        writer = csv.writer(arq)
        writer.writerow(['iteracao','compliance_N_mm','fracao_volume','mudanca_maxima'])
        writer.writerows(historico)
    np.savetxt(PASTA_SAIDA/'densidades_finais.csv',rho.reshape(NY,NX),delimiter=',')
    with open(PASTA_SAIDA/'resumo.txt','w',encoding='utf-8') as arq:
        arq.write(f'Elementos: {nels}\nNos: {len(nodes)}\nForca total: {F[0::2].sum():.8f} N\n'
                  f'Compliance final: {c_final:.10f} N.mm\nVolume final: {rho.mean():.8f}\n'
                  f'Iteracoes: {len(historico)}\nReacao X: {R[0::2].sum():.8f} N\n'
                  f'Deslocamento X medio na borda direita: {U[2*right].mean():.10f} mm\n')
    plt.figure(figsize=(11,3.8))
    plt.imshow(rho.reshape(NY,NX),origin='lower',extent=(0,LX,0,LY),aspect='equal',vmin=0,vmax=1,cmap='gray_r')
    plt.colorbar(label='Densidade relativa')
    plt.xlabel('x (mm)');plt.ylabel('y (mm)');plt.title(f'Topologia SIMP — volume {VOLFRAC:.0%}')
    plt.tight_layout();plt.savefig(PASTA_SAIDA/'topologia.png',dpi=180);plt.close()
    hist = np.asarray(historico)
    plt.figure()
    plt.plot(hist[:,0],hist[:,1]);plt.xlabel('Iteração');plt.ylabel('Compliance (N.mm)')
    plt.grid(True);plt.tight_layout();plt.savefig(PASTA_SAIDA/'convergencia.png',dpi=180);plt.close()
    print('Arquivos salvos em:',PASTA_SAIDA.resolve())

if __name__ == '__main__':
    executar()
