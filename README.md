# primerlab

Sadece Python standart kutuphanesi kullanan, dis paket gerektirmeyen PCR ve Sanger primer tasarim araci.

## Kullanilan yontem

- **Tm hesabi:** SantaLucia (1998) birlesik en yakin komsu (nearest-neighbor) `dH`/`dS` tablosu, terminal baslangic duzeltmesi ve `[Na+]` tuz duzeltmesi (`dS += 0.368 * (N - 1) * ln([Na+])`).
- **Sekonder yapi kontrolleri:** 3' ucu agirlikli self-dimer / cross-dimer taramasi ve stem-loop hairpin uzunluk kontrolu.
- **Filtreler:** 18-24 nt uzunluk, %40-62 GC, en fazla 4 homopolimer, 3' ucunda 1-4 GC clamp, 55-65 C Tm, ciftler arasi `|dTm| <= 2.5 C`.

## Calistirma

```bash
python3 run_primerlab.py --fasta example_locus.fa --target 220 320 --top 5
```

TSV cikti almak icin `--tsv primers.tsv` eklenebilir.

Ornek cikti:

```text
kalip: ALDOB_EXON_REGION (531 bp) | hedef: 220..320 | [Na+]=50.0 mM

[1] urun=267 bp | dTm=0.09 C | capraz_dimer=6 | ceza=3.69
  FWD (185..209, 24 nt, Tm=59.82 C, GC=54.2%, hp=4): CCTCTTCTCCGTGGACAGTTCCAT
  REV (430..452, 22 nt, Tm=59.91 C, GC=54.5%, hp=2): TGGCTCTTGGGCTTGTAGGTGT
```

## Dogrulama

```bash
python3 check_thermo.py
```

## Dosyalar

- `thermo.py`: NN Tm, GC, homopolimer, dimer ve hairpin fonksiyonlari
- `design.py`: hedef bolge tarama ve cift puanlama
- `run_primerlab.py`: CLI giris noktasi
- `example_locus.fa`: 531 bp ornek kalip dizi
- `check_thermo.py`: assert tabanli hizli testler
