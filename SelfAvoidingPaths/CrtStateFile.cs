using System.Numerics;
using System.Text;

namespace SelfAvoidingPaths;

/// <summary>
/// The "modulus residue checksum" files of a CRT campaign. Every line carries a CRC-32C over the
/// campaign id, the modulus and the residue, so a line cut short by a crash (which could still read
/// as a smaller, wrong residue) or altered on disk is dropped and its run repeated. Files of the
/// previous version have no checksums: their complete lines are accepted.
/// </summary>
internal static class CrtStateFile
{
    public static string Line(string id, ulong m, ulong r) => $"{m} {r} {Crc($"{id} {m} {r}"):x8}\n";

    private static uint Crc(string s)
    {
        uint c = uint.MaxValue;
        foreach (byte b in Encoding.UTF8.GetBytes(s)) c = BitOperations.Crc32C(c, b);
        return ~c;
    }

    /// <summary>
    /// The valid (modulus, residue) pairs of <paramref name="text"/>, first occurrence of each modulus.
    /// <paramref name="dropped"/> counts the lines that were not usable.
    /// </summary>
    public static List<(ulong m, ulong r)> Parse(string text, string id, int bits, bool checksums, out int dropped)
    {
        var res = new List<(ulong, ulong)>();
        var seen = new HashSet<ulong>();
        dropped = 0;
        int end = text.LastIndexOf('\n') + 1;            // an unterminated last line is a torn write
        if (text[end..].Trim().Length > 0) dropped++;
        foreach (string raw in text[..end].Split('\n').Skip(1))
        {
            string line = raw.TrimEnd('\r');
            if (line.Length == 0) continue;
            string[] p = line.Split(' ');
            bool ok = p.Length == (checksums ? 3 : 2)
                && ulong.TryParse(p[0], out ulong m) & ulong.TryParse(p[1], out ulong r)
                && r < (m == 0 ? BigInteger.One << bits : m)
                && (!checksums || line + "\n" == Line(id, m, r))
                && seen.Add(m);
            if (!ok) { dropped++; continue; }
            res.Add((ulong.Parse(p[0]), ulong.Parse(p[1])));
        }
        return res;
    }

    /// <summary>Replace the whole file atomically.</summary>
    public static void Write(string path, string header, string id, IEnumerable<(ulong m, ulong r)> pairs)
    {
        var sb = new StringBuilder(header).Append('\n');
        foreach (var (m, r) in pairs) sb.Append(Line(id, m, r));
        string tmp = path + ".tmp";
        using (var fs = new FileStream(tmp, FileMode.Create, FileAccess.Write))
        {
            fs.Write(Encoding.UTF8.GetBytes(sb.ToString()));
            fs.Flush(flushToDisk: true);
        }
        File.Move(tmp, path, overwrite: true);
    }

    public static void Append(string path, string id, ulong m, ulong r)
    {
        using var fs = new FileStream(path, FileMode.Append, FileAccess.Write);
        fs.Write(Encoding.UTF8.GetBytes(Line(id, m, r)));
        fs.Flush(flushToDisk: true);
    }

    /// <summary>Move an unusable file out of the way instead of deleting it.</summary>
    public static string SetAside(string path)
    {
        string bad = path + ".bad";
        for (int i = 2; File.Exists(bad); i++) bad = $"{path}.bad{i}";
        File.Move(path, bad);
        return bad;
    }
}

/// <summary>Write-through or read-through stream that keeps a CRC-32C of everything that passed.</summary>
internal sealed class CrcStream(Stream inner) : Stream
{
    private uint _c = uint.MaxValue;
    public uint Crc => ~_c;

    private void Add(ReadOnlySpan<byte> b)
    {
        uint c = _c;
        var words = System.Runtime.InteropServices.MemoryMarshal.Cast<byte, ulong>(b);
        foreach (ulong w in words) c = BitOperations.Crc32C(c, w);
        foreach (byte x in b[(words.Length * 8)..]) c = BitOperations.Crc32C(c, x);
        _c = c;
    }

    public override void Write(ReadOnlySpan<byte> b) { inner.Write(b); Add(b); }
    public override void Write(byte[] b, int o, int n) => Write(b.AsSpan(o, n));
    public override int Read(Span<byte> b) { int k = inner.Read(b); Add(b[..k]); return k; }
    public override int Read(byte[] b, int o, int n) => Read(b.AsSpan(o, n));
    public override void Flush() => inner.Flush();
    public override bool CanRead => inner.CanRead;
    public override bool CanWrite => inner.CanWrite;
    public override bool CanSeek => false;
    public override long Length => throw new NotSupportedException();
    public override long Position { get => throw new NotSupportedException(); set => throw new NotSupportedException(); }
    public override long Seek(long o, SeekOrigin w) => throw new NotSupportedException();
    public override void SetLength(long v) => throw new NotSupportedException();
}
