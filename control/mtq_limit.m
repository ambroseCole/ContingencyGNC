function m = mtq_limit(m_cmd, m_max)
s = max(abs(m_cmd) ./ m_max);
if s > 1, m = m_cmd / s; else, m = m_cmd; end
end