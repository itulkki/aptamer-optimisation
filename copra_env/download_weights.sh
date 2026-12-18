#!/bin/bash
mkdir weights
cd weights
wget https://huggingface.co/Jesse7/CoPRA/resolve/main/CoPRA_5fold/CoPRA_fold0.ckpt
wget https://huggingface.co/Jesse7/CoPRA/resolve/main/CoPRA_5fold/CoPRA_fold1.ckpt
wget https://huggingface.co/Jesse7/CoPRA/resolve/main/CoPRA_5fold/CoPRA_fold2.ckpt
wget https://huggingface.co/Jesse7/CoPRA/resolve/main/CoPRA_5fold/CoPRA_fold3.ckpt
wget https://huggingface.co/Jesse7/CoPRA/resolve/main/CoPRA_5fold/CoPRA_fold4.ckpt
wget https://zenodo.org/records/15043668/files/rinalmo_giga_pretrained.pt
