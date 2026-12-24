//! Eine einzelne Datei aus einem ZIP-Archiv auspacken (gespeichert oder Deflate, ohne ZIP64).

use std::io::{self, Read, Write};

fn bad(what: &str) -> io::Error {
    io::Error::new(
        io::ErrorKind::InvalidData,
        format!("ZIP-Archiv beschädigt: {what}"),
    )
}

fn le(b: &[u8], at: usize, n: usize) -> io::Result<usize> {
    let s = b
        .get(at..at + n)
        .ok_or_else(|| bad("Verzeichnis zu kurz"))?;
    Ok(s.iter().rev().fold(0, |v, &x| v << 8 | usize::from(x)))
}

/// Schreibt den Eintrag `name` nach `out` und prüft seine CRC-32.
pub fn extract(zip: &[u8], name: &str, out: &mut impl Write) -> io::Result<u64> {
    let end = zip
        .windows(4)
        .rposition(|w| w == b"PK\x05\x06")
        .ok_or_else(|| bad("kein Verzeichnis"))?;
    let entries = le(zip, end + 10, 2)?;
    let mut p = le(zip, end + 16, 4)?;
    for _ in 0..entries {
        let (method, crc, packed) = (
            le(zip, p + 10, 2)?,
            le(zip, p + 16, 4)?,
            le(zip, p + 20, 4)?,
        );
        let (n, x, c) = (
            le(zip, p + 28, 2)?,
            le(zip, p + 30, 2)?,
            le(zip, p + 32, 2)?,
        );
        let local = le(zip, p + 42, 4)?;
        if zip.get(p + 46..p + 46 + n) != Some(name.as_bytes()) {
            p += 46 + n + x + c;
            continue;
        }
        let from = local + 30 + le(zip, local + 26, 2)? + le(zip, local + 28, 2)?;
        let data = zip
            .get(from..from + packed)
            .ok_or_else(|| bad("Eintrag abgeschnitten"))?;
        let mut input: Box<dyn Read + '_> = match method {
            0 => Box::new(data),
            8 => Box::new(flate2::read::DeflateDecoder::new(data)),
            _ => return Err(bad("unbekannte Kompression")),
        };
        let mut sum = flate2::Crc::new();
        let mut buf = vec![0u8; 1 << 18];
        let mut total = 0u64;
        loop {
            let got = input.read(&mut buf)?;
            if got == 0 {
                break;
            }
            sum.update(&buf[..got]);
            out.write_all(&buf[..got])?;
            total += got as u64;
        }
        if sum.sum() as usize != crc {
            return Err(bad("Prüfsumme falsch"));
        }
        return Ok(total);
    }
    Err(bad(&format!("{name} nicht enthalten")))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Archiv mit einem Deflate-Eintrag, von Hand zusammengesetzt.
    fn archive(name: &str, data: &[u8]) -> Vec<u8> {
        let mut enc =
            flate2::write::DeflateEncoder::new(Vec::new(), flate2::Compression::default());
        enc.write_all(data).unwrap();
        let packed = enc.finish().unwrap();
        let mut crc = flate2::Crc::new();
        crc.update(data);
        let mut common = vec![20, 0, 0, 0, 8, 0, 0, 0, 0, 0];
        common.extend(crc.sum().to_le_bytes());
        common.extend((packed.len() as u32).to_le_bytes());
        common.extend((data.len() as u32).to_le_bytes());
        common.extend((name.len() as u16).to_le_bytes());
        common.extend([0, 0]);
        let mut z = b"PK\x03\x04".to_vec();
        z.extend(&common);
        z.extend(name.as_bytes());
        z.extend(&packed);
        let dir = z.len();
        z.extend(b"PK\x01\x02\x14\x00");
        z.extend(&common);
        z.extend([0; 14]);
        z.extend(name.as_bytes());
        let size = z.len() - dir;
        z.extend(b"PK\x05\x06\0\0\0\0\x01\0\x01\0");
        z.extend((size as u32).to_le_bytes());
        z.extend((dir as u32).to_le_bytes());
        z.extend([0, 0]);
        z
    }

    #[test]
    fn entry_is_unpacked_and_checked() {
        let data = b"ID   HLA00001; SV 1;\n".repeat(500);
        let mut z = archive("hla.dat", &data);
        let mut out = Vec::new();
        assert_eq!(extract(&z, "hla.dat", &mut out).unwrap(), data.len() as u64);
        assert_eq!(out, data);
        assert!(extract(&z, "kir.dat", &mut Vec::new()).is_err());
        z[60] ^= 0x10;
        assert!(extract(&z, "hla.dat", &mut Vec::new()).is_err());
        assert!(extract(b"kein Archiv", "hla.dat", &mut Vec::new()).is_err());
    }
}
