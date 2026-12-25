-- ChemeNova Supplier Portal — email notifications (optional)
-- Run after 002_supplier_portal.sql. Uses Resend (free tier) via pg_net.
--
-- After running this, store your settings once (SQL Editor):
--   insert into private.settings (key, value) values
--     ('resend_api_key', 're_xxxxxxxx'),
--     ('notify_email',   'shehan@chemenova.com')
--   on conflict (key) do update set value = excluded.value;
--
-- Optional, only after chemenova.com is verified in Resend (lets Resend send to suppliers):
--   insert into private.settings (key, value) values
--     ('from_email', 'ChemeNova Suppliers <shehan@chemenova.com>'),
--     ('portal_url', 'https://chemenova.com/suppliers/portal')
--   on conflict (key) do update set value = excluded.value;
--
-- Without settings, the triggers do nothing. A failed email never blocks an application.

create extension if not exists pg_net;

create schema if not exists private;
revoke all on schema private from public, anon, authenticated;

create table if not exists private.settings (
  key   text primary key,
  value text not null
);
revoke all on private.settings from public, anon, authenticated;

create or replace function private.h(t text)
returns text
language sql
immutable
as $$
  select replace(replace(replace(replace(coalesce(t, ''), '&', '&amp;'), '<', '&lt;'), '>', '&gt;'), '"', '&quot;');
$$;

create or replace function private.send_email(to_addr text, subject text, html text)
returns void
language plpgsql
security definer
set search_path = private, public
as $$
declare
  api_key   text := (select value from private.settings where key = 'resend_api_key');
  from_addr text := coalesce((select value from private.settings where key = 'from_email'),
                             'ChemeNova Suppliers <onboarding@resend.dev>');
begin
  if api_key is null or to_addr is null or to_addr = '' then
    return;
  end if;
  perform net.http_post(
    url     := 'https://api.resend.com/emails',
    headers := jsonb_build_object('Authorization', 'Bearer ' || api_key,
                                  'Content-Type', 'application/json'),
    body    := jsonb_build_object('from', from_addr,
                                  'to', jsonb_build_array(to_addr),
                                  'subject', subject,
                                  'html', html)
  );
exception when others then
  raise warning 'supplier email to % not sent: %', to_addr, sqlerrm;
end;
$$;

create or replace function private.notify_supplier_change()
returns trigger
language plpgsql
security definer
set search_path = private, public
as $$
declare
  portal text := coalesce((select value from private.settings where key = 'portal_url'),
                          'https://chemenova.com/suppliers/portal');
begin
  if tg_op = 'INSERT' then
    perform private.send_email(
      (select value from private.settings where key = 'notify_email'),
      'New supplier application: ' || new.company_name,
      format('<p><b>%s</b> (%s, %s) applied to the ChemeNova supplier network.</p>'
             '<p>Platforms: %s<br>Certifications: %s<br>Website: %s</p><p>%s</p>'
             '<p>To approve: Supabase → Table Editor → suppliers → set <b>status</b> to <b>approved</b>.</p>',
             private.h(new.company_name), private.h(new.contact_email), private.h(new.country),
             private.h(array_to_string(new.platforms, ', ')),
             private.h(coalesce(nullif(array_to_string(new.certifications, ', '), ''), 'none')),
             private.h(coalesce(new.website, '—')), private.h(new.description)));
  elsif new.status = 'approved' and old.status is distinct from 'approved'
        and exists (select 1 from private.settings where key = 'from_email') then
    perform private.send_email(
      new.contact_email,
      'Your ChemeNova supplier account is approved',
      format('<p>Hi %s,</p><p>Your application to the ChemeNova supplier network is approved.</p>'
             '<p>Sign in at <a href="%s">%s</a> with this email address and the password you chose '
             'when you applied, then add your ingredient listings.</p><p>— ChemeNova</p>',
             private.h(new.company_name), private.h(portal), private.h(portal)));
  end if;
  return new;
end;
$$;

revoke all on function private.send_email(text, text, text) from public, anon, authenticated;
revoke all on function private.notify_supplier_change() from public, anon, authenticated;

drop trigger if exists suppliers_notify on public.suppliers;
create trigger suppliers_notify
  after insert or update of status on public.suppliers
  for each row execute function private.notify_supplier_change();
