Published third-party tables that the scripts read. They are not redistributed with this repository.

Download each file from its source and place it here under the path given in EXTERNAL_FILES.tsv (the table lists,
for every file, the path below data/external/, the md5 checksum and size of the copy that was used, what the file is
and where it comes from, and the scripts that read it). Check the md5 after the download: a file with another
checksum is another version.

    gupta2024/        three supplementary tables of Gupta et al (2024) Nat Commun 15: 5890
    mcquail2024/      two supplementary data files of McQuail et al (2024) Nucleic Acids Res 52: 2323-2339
                      and two files of ProteomeXchange/PRIDE PXD045656
    manzanarez2026/   Dataset S3 of Manzanarez et al (2026) Proc Natl Acad Sci USA 123: e2611560123
    regulondb/        two data sets of RegulonDB release 13.5 (free for academic and noncommercial use; its
                      terms do not allow redistribution inside other data collections)

Another folder can be used in place of data/external/ by setting the environment variable YEAG_EXTERNAL_DATA.
