# Lab 6 — Áudio Espacial | UFABC

Relatório e análise reprodutível de três gravações: estéreo, multicanal e FOA.

## Materiais

[Pasta pública de arquivos](https://drive.google.com/drive/folders/1HvKWUFy4eTVIzBJHLye5HFHNCBxIBFLT)

[Relatório publicado no Google Sites](https://sites.google.com/view/relatrio-1-csm/relat%C3%B3rios/lab-06). A publicação foi conferida nesta execução.

## Reproduzir

Python 3.12. Na pasta deste repositório, instale as dependências de requirements.txt. Baixe os três originais para uma subpasta `originais`, com os nomes `estereo.wav`, `somround_audio.WAV` e `foa_audio.WAV`.

```sh
python -m pip install -r requirements.txt
python analisar.py
python completar.py
```

Os resultados novos serão escritos em `outputs/`. Os resultados da execução documentada ficam em `dados/` e `figuras/`. O script preserva os originais e verifica seus hashes. Os dez canais extraídos (L/R e oito pistas) foram conferidos amostra a amostra contra os originais.

## Binaural

As quatro orientações usam rotação ativa positiva para a esquerda, conversão SN3D para N3D e convolução com `irsOrd1.wav` do IEM. Os filtros são reamostrados de 44,1 para 48 kHz. O ganho adicional comum às quatro versões é +12,0644 dB, limitando o maior pico de amostra do conjunto a -3 dBFS. Preserva-se a cauda de 256 amostras. Não foi usado REAPER; não se afirma equivalência bit a bit com o plug-in IEM. A validação sintética não substitui escuta humana.

Filtros e código de referência: IEM Plug-in Suite, revisão `6e861ea3c3378ac9c97862991644a99e953f60ee`, https://git.iem.at/audioplugins/IEMPluginSuite . Os arquivos do IEM em `work/` conservam sua licença GPLv3, incluída em `work/LICENSE`. A implementação Python da decodificação segue a estrutura de processamento do IEM e é distribuída sob GPLv3. Os áudios originais e as vozes não são relicenciados por este pacote.

## Limites documentais

Não há vídeos, mapa real de montagem nem segundo ponto FOA. O multicanal tem oito pistas sem correspondência comprovada a L/C/R/Ls/Rs; não foi fabricada uma mixagem 5.1. Todas as oito pistas foram extraídas para preservar a evidência. Não foram coletadas notas de ouvintes. Estes itens impedem declarar atendimento integral ao roteiro.

## Figuras

1. RMS temporal em blocos de 100 ms.
2. Correlação de Pearson por arquivo integral.
3. PSD Welch: Hann, 4096 amostras, 50% de sobreposição, escala por hertz.
4. RMS dos dois ouvidos nas quatro orientações, ganho comum.

Métricas não substituem avaliação de localização, inteligibilidade ou naturalidade por ouvintes. As medições são de nível digital e não pressão sonora da sala.
