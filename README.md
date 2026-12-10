# Tarefa Final de Robótica – Partes 5 e 7

Este repositório contém a implementação dos exercícios de programação da disciplina de Introdução a Robótica, baseados no livro *Robótica* de John J. Craig (3ª edição). Os programas resolvem as questões das Partes 5 e 7 da tarefa final, incluindo:

- Transformação de velocidades entre referenciais fixos (`veltrans`);
- Jacobiano do manipulador planar de 3 elos e verificação por diferenças finitas;
- Cálculo de velocidades da ferramenta a partir das velocidades das juntas (com múltiplas soluções de cinemática inversa);
- Planejamento e geração de trajetória com splines cúbicas no espaço de juntas;
- Geração de gráficos e tabela de posições cartesianas.

## Arquivos

- `programas.py` – Contém todas as funções matemáticas, rotinas de cinemática, Jacobiano, planejamento de trajetória e um bloco de testes (`if __name__ == "__main__":`) que imprime resultados de verificação.
- `gera_figuras.py` – Utiliza as funções de `programas.py` para gerar as figuras (`figuras/juntas.pdf`, `figuras/cartesiano_t.pdf`, `figuras/caminho_xy.pdf`) e o arquivo `trajetoria.txt` com as posições cartesianas a cada 0,2 s.

## Requisitos

- Python 3.8 ou superior
- Bibliotecas: `numpy`, `matplotlib`

Instalação das dependências:
```bash
pip install numpy matplotlib